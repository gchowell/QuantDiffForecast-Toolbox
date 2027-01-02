"""End-to-end checks of the main workflows (the role of qdfSmokeTest*.m).

Small bootstrap sizes keep the run to about a minute. Point estimates are
deterministic and are compared with the values the full-size runs give; the
README of the MATLAB toolbox documents the same example (17 calibration rows
of the 1918 influenza series, ten-day forecast).
"""
import os
import warnings

import matplotlib
matplotlib.use("Agg")
import numpy as np
import pytest

import quantdiffforecast as q
from quantdiffforecast.examples import (options_fit_SEIR_flu1918_dist1_3,
                                        options_forecast_EXP_flu1918_dist1_3,
                                        options_forecast_SEIR_flu1918_dist1_3,
                                        options_forecast_SEIR_flu1918_IC)

warnings.simplefilter("ignore")


@pytest.fixture(scope="module")
def out(tmp_path_factory):
    return str(tmp_path_factory.mktemp("output"))


@pytest.fixture(scope="module")
def quick(out):
    o = options_forecast_SEIR_flu1918_dist1_3().copy(output_dir=out, B=30)
    return q.run_forecasting(o, 1, 1, 17, 10, seed=1, verbose=False)


def test_quickstart_point_fit(quick):
    w = quick.windows[0]
    assert abs(w.P[0] - 0.77210) < 2e-3                 # beta
    assert abs(w.P[5] - 1.6930) < 2e-2                  # NB dispersion alpha
    assert abs(w.fval - (-845.43636)) < 1e-3
    assert abs(w.composite[0] - 3.16561) < 1e-2         # R0 = beta / gamma
    assert w.fit_diagnostics["converged"]
    assert quick.accepted_bootstrap == quick.requested_bootstrap == 30


def test_quickstart_outputs(quick, out):
    s = quick.windows[0].series[0]
    assert s.forecast2.shape == (27, 30 * 20)          # 20 predictive draws per refit
    assert list(s.forecast_table.columns) == ["time", "data", "median", "LB", "UB", "model_median",
                                             "predictive_median", "point_forecast", "point_score_uses_model_median"]
    assert s.forecast_table["data"].iloc[17] == 124 and s.forecast_table["data"].iloc[26] == 1104
    pf = s.performance_forecasting
    assert len(pf) == 10 and 30 < pf["WIS"].iloc[-1] < 80 and pf["Coverage 95%PI"].iloc[-1] >= 50
    assert np.isclose(s.scores_by_horizon["WIS"].mean(), pf["WIS"].iloc[-1])
    sfx = ("model_name-SEIR model-fit_index-5-fixI0-1-method-3-dist-3-tstart-1-tend-1-"
           "calibrationperiod-17-horizon-10-1918 Flu-cases.csv")
    for prefix in ("Forecast-", "performance-forecasting-", "scores-byhorizon-", "quantile-"):
        assert os.path.isfile(os.path.join(out, prefix + sfx))
    import pandas as pd
    trajectory = pd.read_csv(os.path.join(out, "Forecast-" + sfx))
    np.testing.assert_allclose(trajectory.model_median, np.quantile(s.forecast1, .5, axis=1, method='inverted_cdf'))
    np.testing.assert_allclose(trajectory.predictive_median,
                               np.maximum(np.quantile(s.forecast2, .5, axis=1, method='inverted_cdf'), 0))
    np.testing.assert_allclose(trajectory.point_forecast, trajectory.predictive_median)
    assert (trajectory.point_score_uses_model_median == 0).all()
    assert np.any(np.abs(trajectory.model_median - trajectory.predictive_median) > 1e-6)
    error = (trajectory.data - trajectory.point_forecast).iloc[17:].to_numpy()
    np.testing.assert_allclose(pf.MAE, np.cumsum(abs(error))/np.arange(1,11))
    np.testing.assert_allclose(pf.MSE, np.cumsum(error**2)/np.arange(1,11))
    assert any(f.startswith("fig-forecast") for f in os.listdir(out))


def test_reproducible_with_seed(out):
    o = options_forecast_EXP_flu1918_dist1_3().copy(output_dir=out, B=8)
    a = q.run_forecasting(o, 1, 1, 17, 5, seed=7, verbose=False, plot=False, save=False)
    b = q.run_forecasting(o, 1, 1, 17, 5, seed=7, n_jobs=2, verbose=False, plot=False, save=False)
    assert np.array_equal(a.windows[0].Phatss, b.windows[0].Phatss)
    assert np.array_equal(a.forecast_model12, b.forecast_model12)


@pytest.mark.parametrize("available_rows", [17, 20, 32])
def test_flu_forecast_csv_target_times(tmp_path, available_rows):
    import pandas as pd

    opts = options_forecast_SEIR_flu1918_dist1_3()
    flu = np.loadtxt(opts.input_path())
    np.savetxt(tmp_path / "as_issued.txt", flu[:available_rows])
    opts = opts.copy(input_dir=str(tmp_path), output_dir=str(tmp_path), cadfilename1="as_issued",
                     getperformance=0, B=4)
    result = q.run_forecasting(opts, 1, 1, 17, 10, seed=1, verbose=False, plot=False)
    q.run_ensemble([opts], ["SEIR"], "equal", 17, 10, "flu-pool", plot=False, verbose=False)
    files = sorted(tmp_path.glob("Forecast-*.csv"))
    assert len(files) == 2
    for path in files:
        table = pd.read_csv(path)
        np.testing.assert_array_equal(table.time, flu[:27, 0])
        n = min(available_rows, 27)
        np.testing.assert_array_equal(table.data[:n], flu[:n, 1])
        assert table.data[n:].isna().all()
        assert np.isfinite(table.predictive_median).all()
    single = pd.read_csv(next(tmp_path.glob("Forecast-model_name-SEIR*.csv")))
    draws = result.windows[0].series[0].forecast2
    np.testing.assert_array_equal(single.predictive_median, np.quantile(draws, .5, axis=1, method='inverted_cdf'))

    truth = tmp_path / "truth.csv"
    pd.DataFrame(flu[17:27], columns=["time", "data"]).to_csv(truth, index=False)
    scores = q.benchmark_point_scores(truth, files, [17, 17])
    assert scores["n_targets"] == 10


def test_fit_only(out):
    o = options_fit_SEIR_flu1918_dist1_3().copy(output_dir=out, B=10)
    r = q.run_fit(o, 1, 1, 17, seed=1, verbose=False, plot=False)
    assert abs(r.windows[0].P[0] - 0.77210) < 2e-3 and r.forecastingperiod == 0
    assert r.windows[0].series[0].forecast2.shape[0] == 17


@pytest.mark.parametrize("method1,dist1", [(0, 0), (0, 1), (0, 2), (1, 1), (4, 4), (5, 5), (6, 6)])
def test_every_method(out, method1, dist1):
    o = options_forecast_SEIR_flu1918_dist1_3().copy(output_dir=out, B=6, method1=method1, dist1=dist1)
    r = q.run_forecasting(o, 1, 1, 17, 10, seed=1, verbose=False, plot=False, save=False)
    assert 0.70 < r.windows[0].P[0] < 0.85 and np.all(np.isfinite(r.forecast_model12))


def test_unsupported_method_and_negative_counts(out, tmp_path):
    o = options_forecast_SEIR_flu1918_dist1_3().copy(output_dir=out, method1=2)
    with pytest.raises(q.QuantDiffForecastError, match="UnsupportedMethod"):
        q.run_forecasting(o, verbose=False, plot=False)
    d = np.loadtxt(o.input_path())
    d[5, 1] = -3
    np.savetxt(tmp_path / "neg.txt", d)
    o = options_forecast_SEIR_flu1918_dist1_3().copy(output_dir=out, input_dir=str(tmp_path),
                                                     cadfilename1="neg")
    with pytest.raises(q.QuantDiffForecastError, match="NegativeCounts"):
        q.run_forecasting(o, verbose=False, plot=False)


def test_rolling_windows_with_initial_fcn(out):
    o = options_forecast_SEIR_flu1918_IC().copy(output_dir=out, B=6)
    r = q.run_forecasting(o, 1, 2, 17, 10, seed=1, verbose=False, plot=False)
    assert len(r.windows) == 2 and list(r.parameters["time"]) == [1, 2]
    assert abs(r.windows[0].P[0] - 0.5765) < 5e-3      # beta of the window-specific model


def test_compare_and_ensemble(quick, out):
    a = options_forecast_SEIR_flu1918_dist1_3().copy(output_dir=out, B=30)
    b = options_forecast_EXP_flu1918_dist1_3().copy(output_dir=out, B=30)
    R = q.compare_forecasts([a, b], [[1, 17]], 10, labels=["SEIR", "EXP"], run=True, seed=1,
                            name="test", verbose=False)
    assert list(R["summary"]["model"]) == ["SEIR", "EXP"] and R["summary"]["nTargets"].iloc[0] == 10
    assert np.all(np.isfinite(R["summary"]["relWIS"]))
    E = q.run_ensemble([a, b], ["SEIR", "EXP"], -1, 17, 10, "test-equal", plot=False, verbose=False)
    assert np.allclose(E["weights"], 0.5) and np.all(np.isfinite(E["relWIS_ens"]))
    import csv
    from pathlib import Path
    soft = q.run_ensemble([a, b], ["SEIR", "EXP"], "softmax_calibration_wis", 17, 10,
                          "test-softmax", plot=False, verbose=False)
    with next(Path(out).glob("ensemble-weights-*test-softmax*.csv")).open() as handle:
        audit = list(csv.DictReader(handle))
    assert [row["member"] for row in audit] == ["SEIR", "EXP"]
    assert all(row["weight_rule"] == "softmax_calibration_wis" and row["weight_code"] == "3" for row in audit)
    scores = np.array([float(row["calibration_wis"]) for row in audit])
    expected = np.exp(-scores / np.median(scores))
    np.testing.assert_allclose(soft["weights"][0], expected / expected.sum())
    np.testing.assert_allclose([float(row["weight"]) for row in audit], soft["weights"][0])
    daily = quick.windows[0].series[0].scores_by_horizon
    np.testing.assert_array_equal(daily.baseline_window, 7)
    np.testing.assert_allclose(R["perHorizon"].query("model == 'SEIR'").WIS_baseline, daily.WIS_baseline)
    np.testing.assert_allclose(E["performanceF_ens_byhorizon"][0].WIS_baseline_flat, daily.WIS_baseline.expanding().mean())
    traj = E["forecast"][0].iloc[-10:]
    assert (traj.point_score_uses_model_median == 0).all()
    np.testing.assert_allclose(traj.predictive_median, traj.point_forecast)
    assert np.isfinite(traj.model_median).all()
    error = (traj.data-traj.point_forecast).to_numpy()
    np.testing.assert_allclose(E["performanceF_ens_byhorizon"][0].MAE,np.cumsum(abs(error))/np.arange(1,11))
    np.testing.assert_allclose(E["performanceF_ens_byhorizon"][0].MSE,np.cumsum(error**2)/np.arange(1,11))
    blocked = q.compare_forecasts([a], [[1,17]], 10, aggregate=2, save=False, verbose=False)
    data = np.loadtxt(a.input_path())[:27,1]
    totals = data[1:17].reshape(8,2).sum(axis=1)
    forecasts, _ = q.baseline_forecast(np.column_stack((np.arange(8), totals)),5)
    truth = data[17:].reshape(5,2).sum(axis=1)
    direct = q.forecast_scores(forecasts[8:],np.column_stack((np.arange(5), truth)),0,5)
    np.testing.assert_allclose(blocked["perHorizon"].WIS_baseline, direct["perHorizon"].WIS)
    with pytest.raises(ValueError, match="baseline window"):
        q.compare_forecasts([a,b.copy(baseline_window=1)], [[1,17]],10)
    with pytest.raises(FileNotFoundError, match="missing"):
        q.compare_forecasts([a], [[46, 7]], 3, save=False, verbose=False)


def test_profile_likelihood(out):
    o = options_fit_SEIR_flu1918_dist1_3().copy(output_dir=out)
    PL = q.run_profile_likelihood(o, 1, 17, seed=1, paramIndex=[0], numstartpoints=2, verbose=False)
    p = PL["param"][0]
    assert PL["referenceStatus"] == "validated" and p["status"].startswith("finite interval")
    assert abs(p["CI"][0] - 0.7416) < 5e-3 and abs(p["CI"][1] - 0.8017) < 5e-3


def test_simulate_and_recover(out, tmp_path):
    from quantdiffforecast.examples import options_forecast_PII_EXPO_r_dist1_3
    o = options_forecast_PII_EXPO_r_dist1_3().copy(output_dir=out, input_dir=str(tmp_path), B=12)
    F, curves, truth = q.run_simulate(o, 30, 5, seed=1)
    assert curves.shape == (60, 2) and truth == {"dist1": 3, "factor1": 5.0, "d": 1.0}
    q.run_practical_identifiability(o, 30, 5, replicates=2, output_dir=str(tmp_path / "study"),
                                    verbose=False)
    S = q.summarize_identifiability(str(tmp_path / "study"), [30], 2, [0, 2], [0.18, 5], ["r", "alpha"])
    assert S["converged"].iloc[0] == 2 and abs(S["bias_MLE"].iloc[0]) < 0.01


def test_two_observed_series(out, tmp_path):
    """Prevalence (a state level) and incidence (increments) fitted together."""
    truth = np.array([0.8, 1 / 1.9, 1 / 4.1, 100000.0])
    F = q.solve_ode(q.models.SEIR1, np.arange(40.0), [100000 - 10, 0, 10, 0, 10], truth)
    rng = np.random.default_rng(3)
    prev = rng.poisson(F[:, 2]).astype(float)
    inc = rng.poisson(np.abs(np.r_[F[0, 4], np.diff(F[:, 4])])).astype(float)
    prev[0] = inc[0] = 10
    np.savetxt(tmp_path / "two-series.txt", np.column_stack([np.arange(40.0), prev, inc]))
    o = q.Options(
        cadfilename1="two-series", caddisease="sim", datatype="cases", method1=1, dist1=1,
        numstartpoints=5, B=8, model=q.Model(q.models.SEIR1, "SEIR two series"),
        params=q.Params(label=["beta", "kappa", "gamma", "N"], LB=[0.01, 0.01, 0.01, 20],
                        UB=[10, 2, 2, 1e6], initial=[0.6, 1 / 1.9, 1 / 4.1, 100000],
                        fixed=[0, 1, 0, 1], fixI0=1, logscale=True, polish=True),
        vars=q.Vars(["S", "E", "I", "R", "C"], [100000 - 10, 0, 10, 0, 10], [2, 4], [0, 1]),
        windowsize1=25, forecastingperiod=7, input_dir=str(tmp_path), output_dir=out)
    r = q.run_forecasting(o, 1, 1, 25, 7, seed=2, verbose=False, plot=False)
    w = r.windows[0]
    assert abs(w.P[0] - 0.8) < 0.05 and abs(w.P[2] - 1 / 4.1) < 0.02      # beta and gamma recovered
    assert [s.fit_index for s in w.series] == [2, 4]
    assert w.series[0].forecast2.shape[0] == 32 and w.series[1].data1[0, 1] == 10


def test_data_and_output_locations(tmp_path, monkeypatch):
    """Bundled data are found by name from any folder; ./input takes precedence;
    output defaults to ./output of the working folder."""
    monkeypatch.chdir(tmp_path)
    o = options_forecast_EXP_flu1918_dist1_3().copy(B=4)
    assert os.path.dirname(o.input_path()) == os.path.join(os.path.dirname(q.__file__), "data")
    r = q.run_forecasting(o, 1, 1, 17, 3, seed=1, verbose=False, plot=False)
    assert os.path.samefile(r.output_dir, tmp_path / "output") and os.listdir(tmp_path / "output")
    os.mkdir(tmp_path / "input")
    np.savetxt(tmp_path / "input" / "curve-flu1918SF.txt", np.loadtxt(o.input_path()))
    assert os.path.samefile(os.path.dirname(o.input_path()), tmp_path / "input")

def test_negative_predictive_median_scores_exported_point(tmp_path, monkeypatch):
    from quantdiffforecast import runners

    original = runners.observation_draws

    def negative_observations(means, count, *args):
        if count == 20:  # only predictive replicates, after fitting
            return np.tile(np.linspace(-4., 1., count), (len(means), 1))
        return original(means, count, *args)

    monkeypatch.setattr(runners, "observation_draws", negative_observations)
    o = options_forecast_EXP_flu1918_dist1_3().copy(output_dir=str(tmp_path), B=4, numstartpoints=1)
    result = q.run_forecasting(o, 1, 1, 17, 2, seed=1, verbose=False, plot=False)
    s = result.windows[0].series[0]
    assert (s.forecast_table.predictive_median == 0).all()
    err = s.forecast_table.data.iloc[-2:].to_numpy()
    np.testing.assert_allclose(s.performance_forecasting.MAE,np.cumsum(abs(err))/[1,2])
    np.testing.assert_allclose(s.performance_forecasting.MSE,np.cumsum(err**2)/[1,2])
    np.testing.assert_allclose(s.scores_by_horizon.absolute_error_at_lead,abs(err))


def test_pooled_model_median_preserves_member_weights():
    from quantdiffforecast.compare import _pooled_model_median

    a = {"forecast1": np.array([[1.,2.,3.],[4.,5.,6.]])}
    b = {"forecast1": np.array([[20.],[30.]])}
    np.testing.assert_array_equal(_pooled_model_median([a,b],[.75,.25],2),[2.,5.])
    assert np.isnan(_pooled_model_median([a,{}],[.75,.25],2)).all()
    np.testing.assert_array_equal(_pooled_model_median([a,{}],[1.,0.],2),[2.,5.])
