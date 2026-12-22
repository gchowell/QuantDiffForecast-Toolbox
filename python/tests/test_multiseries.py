"""One saved forecast per measured series, from fitting through model pooling."""
from pathlib import Path
import shutil

import matplotlib
import numpy as np
import pandas as pd
import pytest

import quantdiffforecast as q

matplotlib.use("Agg")

W, H = 10, 4
TAGS = ("series-1-fit_index-1-fit_diff-0", "series-2-fit_index-2-fit_diff-1")


def _growth(t, x, p, extra):
    return np.array([p[0], 6 * p[0]])


def _reordered(t, x, p, extra):
    return np.array([6 * p[0], p[0]])


def _accumulator(t, x, p, extra):
    # Integrating the second state over day j gives 10 + rate * j.
    return np.array([0, 10 + p[0] * (t + 0.5)])


def _options(tmp_path):
    return q.Options(
        cadfilename1="pair", caddisease="test", datatype="counts", method1=1, dist1=1,
        numstartpoints=1, B=5, model=q.Model(_growth, "first"),
        params=q.Params(["rate"], [1], [5], [3], [0]),
        vars=q.Vars(["level", "counter"], [10, 5], [0, 1], [0, 1]),
        windowsize1=W, forecastingperiod=H, input_dir=str(tmp_path), output_dir=str(tmp_path),
        printscreen1=False)


def _data(tmp_path):
    t = np.arange(W + H)
    data = np.column_stack([t, 10 + 3*t, np.where(t == 0, 5, 18)])
    np.savetxt(tmp_path / "pair.txt", data)
    return data


def test_series_round_trip_and_ensembles(tmp_path):
    """Both series survive two calls with the same comparison and ensemble names."""
    data = _data(tmp_path)
    a = _options(tmp_path)
    b = a.copy(model=q.Model(_reordered, "second"),
               vars=q.Vars(["counter", "level"], [5, 10], [1, 0], [0, 1]))
    models = [a, b]
    runs = [q.run_forecasting(o, seed=5, verbose=False) for o in models]
    q.plot_forecast(runs[0])
    for pos in range(2):
        result = q.compare_forecasts(models, [[1, W]], H, fit_index=pos, verbose=False)
        for k, run in enumerate(runs):
            s = run.windows[0].series[pos]
            path = tmp_path / result["files"][0][k]
            state = int(models[k].vars.fit_index[pos])
            assert f"series-{pos+1}-fit_index-{state+1}-fit_diff-{pos}-" in path.name
            saved = q.load_forecast(path)
            np.testing.assert_array_equal(saved["forecast2"], s.forecast2)
            assert saved["meta"]["series_index0"] == pos
            assert saved["meta"]["fit_index0"] == state
            assert saved["meta"]["fit_diff"] == pos
            scores = s.performance_forecasting.iloc[-1]
            np.testing.assert_allclose(result["summary"].iloc[k][["MAE", "WIS"]].to_numpy(float),
                                       scores[["MAE", "WIS"]].to_numpy(float))
        pool = q.run_ensemble(models, ["A", "B"], "equal", W, H, "pool",
                              fit_index=np.int64(pos), plot=True, verbose=False)
        assert pool["series"] == result["series"] == {
            "series_index0": pos, "fit_index0": pos, "fit_diff": pos}
        np.testing.assert_array_equal(pool["forecast"][0]["data"], data[:, pos+1])
        assert Path(result["savedFiles"]["summary"]).name == f"scores-comparison-comparison-summary-{TAGS[pos]}.csv"

    for pos, tag in enumerate(TAGS):
        for prefix in ("Forecast", "quantile", "performance-calibration", "performance-forecasting"):
            assert len(list(tmp_path.glob(f"{prefix}-model_name-first-{tag}-*.csv"))) == 1
            assert len(list(tmp_path.glob(f"{prefix}-model_name-pool-*-{tag}.csv"))) == 1
        assert len(list(tmp_path.glob(f"scores-byhorizon-model_name-first-{tag}-*.csv"))) == 1
        assert len(list(tmp_path.glob(f"ensemble-weights-model_name-pool-*-{tag}.csv"))) == 1
        assert (tmp_path / f"fig-ensemble-pool-calibrationperiod-{W}-{tag}.png").is_file()
        for kind in ("forecast", "performance"):
            assert len(list(tmp_path.glob(f"fig-{kind}-first-{tag}-*.png"))) == 1
        for table in ("perhorizon", "byhorizon", "summary"):
            assert (tmp_path / f"scores-comparison-comparison-{table}-{tag}.csv").is_file()
        per = pd.read_csv(tmp_path / f"scores-comparison-comparison-perhorizon-{tag}.csv")
        np.testing.assert_array_equal(per.observed, np.tile(data[W:, pos+1], 2))
        pooled = pd.read_csv(next(tmp_path.glob(f"Forecast-model_name-pool-*-{tag}.csv")))
        np.testing.assert_array_equal(pooled.data, data[:, pos+1])


def test_mixed_members_tag_joint_outputs_using_first_mapping(tmp_path):
    data = _data(tmp_path)
    multi = _options(tmp_path)
    single = multi.copy(cadfilename1="single", model=q.Model(_accumulator, "single"),
                        vars=q.Vars(["unused", "integral"], [1, 10], [1], [1]))
    np.savetxt(single.input_path(), data[:, :2])
    models = [single, multi]
    comparison = q.compare_forecasts(models, [[1, W]], H, run=True, name="mix", verbose=False)
    pool = q.run_ensemble(models, ["A", "B"], "equal", W, H, "mix", plot=False, verbose=False)
    tag = "series-1-fit_index-2-fit_diff-1"
    assert "-series-" not in comparison["files"][0][0]
    assert TAGS[0] in comparison["files"][0][1]
    assert pool["series"] == comparison["series"] == {
        "series_index0": 0, "fit_index0": 1, "fit_diff": 1}
    assert (tmp_path / f"scores-comparison-mix-summary-{tag}.csv").is_file()
    pooled = pd.read_csv(next(tmp_path.glob(f"Forecast-model_name-mix-*-{tag}.csv")))
    np.testing.assert_array_equal(pooled.data, data[:, 1])


def test_single_series_names_stay_unchanged(tmp_path):
    o = q.examples.options_forecast_EXP_flu1918_dist1_3().copy(
        input_dir=str(tmp_path), output_dir=str(tmp_path), numstartpoints=1, B=5, method1=1, dist1=1)
    t = np.arange(W + H)
    np.savetxt(o.input_path(), np.column_stack([t, np.r_[10, np.round(np.diff(10*np.exp(0.18*t)))]]))
    q.run_forecasting(o, 1, 1, W, H, seed=5, plot=False, verbose=False)
    result = q.compare_forecasts([o], [[1, W]], H, name="one", verbose=False)
    q.run_ensemble([o], ["EXP"], "equal", W, H, "one", plot=False, verbose=False)
    assert result["files"][0][0] == (
        "Forecast-ODEModel-curve-flu1918SF.txt-model_name-EXP model-fit_index-1-fixI0-1-"
        "method-1-dist-1-tstart-1-tend-1-calibrationperiod-10-forecastingperiod-4.npz")
    assert (tmp_path / "scores-comparison-one-summary.csv").is_file()
    assert (tmp_path / ("Forecast-model_name-one-weight_type1--1-method-1-dist-1-"
                        "tstart-1-tend-1-calibrationperiod-10-horizon-4-1918 Flu-cases.csv")).is_file()


def test_each_reader_rejects_a_swapped_slice(tmp_path):
    _data(tmp_path)
    o = _options(tmp_path)
    q.run_forecasting(o, seed=5, verbose=False)
    paths = [next(tmp_path.glob(f"Forecast-ODEModel-*-{tag}-*.npz")) for tag in TAGS]
    shutil.copyfile(paths[1], paths[0])
    with pytest.raises(q.QuantDiffForecastError, match="requested series"):
        q.compare_forecasts([o], [[1, W]], H, fit_index=0)
    with pytest.raises(q.QuantDiffForecastError, match="requested series"):
        q.run_ensemble([o], ["A"], "equal", W, H, "pool", fit_index=0)


@pytest.mark.parametrize("idx,diff", [
    ([0, 0], [0, 1]), ([1, 1], [1, 1]), ([0], [2]), ([0], [0.5]),
    ([0.25], [1]), ([-1], [0]), ([2], [1]), ([], []), ([0, 1], [0]), ([[0]], [0]),
])
def test_reject_invalid_mapping(idx, diff):
    with pytest.raises(q.QuantDiffForecastError, match="fit_index|fit_diff"):
        q.Vars(["A", "B"], [10, 5], idx, diff)


def test_reject_state_count_mismatch(tmp_path):
    with pytest.raises(q.QuantDiffForecastError, match="vars.initial"):
        q.Vars(["A", "B"], [10], [0], [0])
    o = _options(tmp_path)
    o.vars.initial = [10, 5, 2]
    with pytest.raises(q.QuantDiffForecastError, match="vars.initial"):
        q.run_simulate(o)


def test_recheck_edited_mapping_before_file_io(tmp_path):
    o = _options(tmp_path)
    o.vars.fit_index[1] = 0
    with pytest.raises(q.QuantDiffForecastError, match="Duplicate"):
        q.observation_curve(np.zeros((3, 2)), o.vars)
    with pytest.raises(q.QuantDiffForecastError, match="Duplicate"):
        q.run_forecasting(o)
    with pytest.raises(q.QuantDiffForecastError, match="Duplicate"):
        q.compare_forecasts([o], [[1, W]], H, run=True)
    with pytest.raises(q.QuantDiffForecastError, match="Duplicate"):
        q.run_ensemble([o], ["A"], "equal", W, H, "pool")
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("runner", [q.run_simulate, q.run_practical_identifiability,
                                     q.run_profile_likelihood, q.run_fit])
def test_recheck_mapping_before_simulation_or_fit(tmp_path, runner):
    o = _options(tmp_path).copy(output_dir=str(tmp_path / "out"), input_dir=str(tmp_path / "in"))
    o.vars.fit_index = [1, 1]
    with pytest.raises(q.QuantDiffForecastError, match="Duplicate"):
        runner(o)
    o.vars.fit_index = [0, 1]
    o.vars.fit_diff = [0, 0.5]
    with pytest.raises(q.QuantDiffForecastError, match="fit_diff"):
        runner(o)
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("pos", [-1, 2, 0.5, True, np.bool_(False), "0"])
def test_reject_invalid_selectors_before_file_io(tmp_path, pos):
    o = _options(tmp_path)
    with pytest.raises(q.QuantDiffForecastError, match="fit_index"):
        q.compare_forecasts([o], [[1, W]], H, fit_index=pos, run=True)
    with pytest.raises(q.QuantDiffForecastError, match="fit_index"):
        q.run_ensemble([o], ["A"], "equal", W, H, "pool", fit_index=pos)
    assert not list(tmp_path.iterdir())


def test_reject_position_absent_from_second_member(tmp_path):
    a = _options(tmp_path)
    b = a.copy(vars=q.Vars(["level", "counter"], [10, 5], [0], [0]))
    with pytest.raises(q.QuantDiffForecastError, match="member 2"):
        q.compare_forecasts([a, b], [[1, W]], H, fit_index=1, run=True)
    with pytest.raises(q.QuantDiffForecastError, match="member 2"):
        q.run_ensemble([a, b], ["A", "B"], "equal", W, H, "pool", fit_index=1)
    assert not list(tmp_path.iterdir())
