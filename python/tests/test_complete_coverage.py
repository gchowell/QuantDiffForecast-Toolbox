"""A running percentage requires every target through that lead."""
import numpy as np
import pandas as pd
import pytest

import quantdiffforecast as q
from quantdiffforecast.examples import options_forecast_EXP_flu1918_dist1_3


def fixture(values):
    # The three intervals are [0, 2], [3, 5], [7, 9]. Include both endpoints.
    y = np.r_[2., 3., 4., values]
    data = np.column_stack((np.arange(y.size), y))
    bounds = np.array([[2, 2], [3, 3], [4, 4], [0, 2], [3, 5], [7, 9]], float)
    draws = np.repeat(bounds, 50, axis=1)
    return data, draws


def check_scores(data, draws, hits):
    cal = data[:3]
    qc, qf, levels = q.compute_quantiles(cal, draws, 3)
    perf = q.compute_forecast_performance(cal, data, draws, draws, 3)
    _, wis = q.compute_wis(cal, data, draws, 3)
    _, pool = q.scores_from_quantiles(np.vstack((qc, qf)), levels, data, 3, 3)
    scored = q.forecast_scores(draws, data, 3, 3)
    hits = np.asarray(hits, float)
    expected = np.array([100 * np.mean(hits[:h]) for h in (1, 2, 3)])
    assert perf["PIC"] == 100
    np.testing.assert_allclose(perf["PIF"][:, 1], expected)
    np.testing.assert_allclose(pool[:, 3], expected)
    np.testing.assert_allclose(scored["perHorizon"]["coverage95_pct_at_lead"], 100 * hits)
    np.testing.assert_allclose(scored["perHorizon"]["coverage95_pct_through_lead"], expected)
    np.testing.assert_allclose(scored["cumulative"]["coverage95"], expected)
    np.testing.assert_allclose(scored["summary"]["coverage95"], expected[-1])
    assert scored["summary"]["nScored"] == np.isfinite(hits).sum()
    for field, name, col in [("MAE", "MAEF", 1), ("MSE", "MSEF", 2), ("WIS", None, 4)]:
        series = perf[name] if name else wis
        np.testing.assert_array_equal(np.isnan(series[:, 1]), np.isnan(expected))
        np.testing.assert_allclose(series[:, 1], pool[:, col])
        np.testing.assert_allclose(series[:, 1], scored["cumulative"][field])


@pytest.mark.parametrize("mask", range(8))
def test_all_missing_patterns(mask):
    data, draws = fixture([0., 6., 9.])
    hits = np.array([1., 0., 1.])
    missing = [(mask >> j) & 1 == 1 for j in range(3)]
    data[3:, 1][missing] = np.nan
    hits[missing] = np.nan
    check_scores(data, draws, hits)


@pytest.mark.parametrize("absent", [np.inf, -np.inf])
def test_nonfinite_observation_is_unknown(absent):
    data, draws = fixture([0., absent, 9.])
    check_scores(data, draws, [1., np.nan, 1.])


@pytest.mark.parametrize("available", [0, 1, 2])
def test_trailing_targets(available):
    data, draws = fixture([0., 6., 9.])
    hits = np.array([1., 0., 1.])
    hits[available:] = np.nan
    check_scores(data[:3 + available], draws, hits)


def test_aggregated_targets():
    data, draws = fixture([0., np.nan, 9.])
    data = np.vstack([data, [6., 4.]])
    draws = np.vstack([draws, np.full(draws.shape[1], 4.)])
    scores = q.forecast_scores(draws, data, 3, 4, aggregate=2)
    np.testing.assert_allclose(scores["perHorizon"].cover95, [np.nan, 1.])
    assert scores["cumulative"].coverage95.isna().all()
    assert np.isnan(scores["summary"]["coverage50"])


def test_missing_timestamp_cannot_shift_targets():
    data, draws = fixture([0., 6., 9.])
    data[4:, 0] += 1
    with pytest.raises(ValueError, match="consecutive"):
        q.compute_forecast_performance(data[:3], data, draws, draws, 3)
    with pytest.raises(ValueError, match="consecutive"):
        q.forecast_scores(draws, data, 3, 3)
    qc, qf, levels = q.compute_quantiles(data[:3], draws, 3)
    with pytest.raises(ValueError, match="consecutive"):
        q.scores_from_quantiles(np.vstack([qc, qf]), levels, data, 3, 3)


def test_missing_interval_limit():
    data, draws = fixture([0., 4., 9.])
    qc, qf, levels = q.compute_quantiles(data[:3], draws, 3)
    qf[1, 1] = np.nan
    _, f = q.scores_from_quantiles(np.vstack([qc, qf]), levels, data, 3, 3)
    np.testing.assert_allclose(f[:, 3], [100., np.nan, np.nan])


def test_runner_and_ensemble_exports(tmp_path):
    counts = [4, 5, 5, 7, 9, 10, 4, 13, 9, 20, 18, 30, 29, 36, 57, 48, 58, 108, np.nan, 188]
    np.savetxt(tmp_path / "flu.txt", np.c_[np.arange(20), counts])
    a = options_forecast_EXP_flu1918_dist1_3().copy(
        method1=1, dist1=1, B=8, numstartpoints=3, input_dir=str(tmp_path),
        output_dir=str(tmp_path), cadfilename1="flu", baseline_window=7)
    a.params.LB[0], a.params.UB[0] = .001, 1.
    b = a.copy()
    b.model.name = "EXP fixed rate"
    b.params.initial[0] = b.params.LB[0] = b.params.UB[0] = .277
    for opts in (a, b):
        q.run_forecasting(opts, 1, 1, 17, 3, seed=1, plot=False, verbose=False)
    expected = [100., np.nan, np.nan]
    files = list(tmp_path.glob("performance-forecasting-*.csv"))
    assert len(files) == 2
    for path in files:
        np.testing.assert_allclose(pd.read_csv(path)["Coverage 95%PI"], expected)
    for path in tmp_path.glob("scores-byhorizon-*.csv"):
        tab = pd.read_csv(path)
        np.testing.assert_allclose(tab.coverage95_pct_at_lead, [100., np.nan, 100.])
        np.testing.assert_allclose(tab.coverage95_pct_through_lead, expected)
    for path in tmp_path.glob("Forecast-*.npz"):
        with np.load(path) as saved:
            assert np.isnan(saved["PIFSS"][-1])
    combo = q.run_ensemble([a, b], ["A", "B"], -1, 17, 3, "pool", plot=False, verbose=False)
    np.testing.assert_allclose(combo["performanceF_ens_byhorizon"][0]["Coverage 95%PI"], expected)
    assert np.isnan(combo["performanceF_models"][0, 2, :]).all()
    assert np.isnan(combo["performanceF_ens"][0, 2])
    table = pd.read_csv(next(tmp_path.glob("performance-forecasting-*pool*.csv")))
    np.testing.assert_allclose(table["Coverage 95%PI"], expected)
    assert np.isfinite(table.WIS_at_lead.iloc[-1])
    comparison = q.compare_forecasts([a, b], [[1, 17]], 3, labels=["A", "B"], verbose=False)
    assert comparison["summary"].nTargets.tolist() == [2, 2]
    assert comparison["summary"][["coverage50", "coverage95"]].isna().all().all()
    np.testing.assert_allclose(comparison["byHorizon"].coverage95, [100., np.nan, 100.] * 2)
    assert comparison["byHorizon"].nWindows.tolist() == [1, 0, 1, 1, 0, 1]

    # Matching missing targets are allowed. A different available target still fails.
    counts[-2] = 141
    np.savetxt(tmp_path / "revised.txt", np.c_[np.arange(20), counts])
    revised = b.copy(cadfilename1="revised")
    q.run_forecasting(revised, 1, 1, 17, 3, seed=1, plot=False, verbose=False)
    with pytest.raises(ValueError, match="different data"):
        q.run_ensemble([a, revised], ["A", "B"], -1, 17, 3, "mismatch", plot=False, verbose=False)
    with pytest.raises(ValueError, match="different data"):
        q.compare_forecasts([a, revised], [[1, 17]], 3, labels=["A", "B"], verbose=False)
