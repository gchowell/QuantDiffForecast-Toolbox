"""The comparison reference and the scored distribution must be independent of presentation."""
import numpy as np
import pandas as pd
import pytest

import quantdiffforecast as q
from quantdiffforecast.runners import forecast_member_name


W, H = 10, 4
DATA = np.c_[np.arange(W + H), [10, 14, 16, 20, 22, 26, 28, 32, 34, 38, 42, 48, 47, 54]]


def _slope(t, x, p, extra):
    return np.array([p[0]])


def _save(folder, name, refits):
    # A fixed parameter avoids optimizer variation and keeps the bootstrap cheap.
    opts = q.Options(
        cadfilename1=name, caddisease="test", datatype="counts", method1=1, dist1=1,
        numstartpoints=1, B=refits, model=q.Model(_slope, name), name=name,
        params=q.Params(["rate"], [3], [3], [3], [1]),
        vars=q.Vars(["Y"], [10], [0], [0]), windowsize1=W, forecastingperiod=H,
        input_dir=str(folder), output_dir=str(folder))
    np.savetxt(opts.input_path(), DATA)
    series = q.run_forecasting(opts, seed=12, plot=False, verbose=False).windows[0].series[0]
    assert series.forecast2.shape == (W + H, 20 * refits)
    return opts, series


@pytest.fixture(scope="module")
def members(tmp_path_factory):
    folder = tmp_path_factory.mktemp("unequal_draw_counts")
    return _save(folder, "A", 5), _save(folder, "B", 40)


def _compare(opts, rule, **kwargs):
    return q.compare_forecasts(opts, [[1, W]], H, baseline=rule, seed=1, save=False,
                               verbose=False, **kwargs)


def _pool(opts, rule="equal", **kwargs):
    return q.run_ensemble(opts, [o.name for o in opts], rule, W, H, "pool", seed=1,
                          plot=False, verbose=False, **kwargs)


@pytest.mark.parametrize("rule", ["trend", "flat_legacy", "flat"])
@pytest.mark.parametrize("budget", [None, 319])
def test_reference_is_independent_of_order_and_member_draw_count(members, rule, budget):
    (a, _), (b, _) = members
    overrides = {} if budget is None else {"baseline_draws": budget}
    ab = _compare([a, b], rule, **overrides)
    ba = _compare([b, a], rule, **overrides)
    for table, index in [("summary", ["model"]), ("perHorizon", ["model", "horizon"])]:
        cols = ["WIS", "WIS_baseline", "relWIS"]
        pd.testing.assert_frame_equal(ab[table].set_index(index)[cols].sort_index(),
                                      ba[table].set_index(index)[cols].sort_index(), check_exact=True)

    # Simulated draws come in antithetic pairs. The empirical grid is fixed.
    simulated = 6000 if budget is None else 320
    n = 200 if rule == "flat" else simulated
    assert ab["baseline_draws"] == n
    assert (ab["perHorizon"].baseline_draws == n).all()
    bd, _ = q.baseline_forecast(DATA[:W], H, rule, Ndraws=n, seed=1)
    ref = q.forecast_scores(bd, DATA, W, H)
    for label in ("A", "B"):
        block = ab["perHorizon"].loc[ab["perHorizon"].model == label]
        np.testing.assert_allclose(block.WIS_baseline, ref["perHorizon"].WIS, rtol=1e-12)
    if rule != "flat_legacy":
        # Plotting and the number of members must not change the baseline either.
        for opts, nens in [([a, b], None), ([b, a], 34), ([b], 0)]:
            e = _pool(opts, Nens=nens, **overrides)
            tab = e["performanceF_ens_byhorizon"][0]
            assert e["baseline_draws"] == simulated
            assert (tab.trend_baseline_draws == simulated).all()
            np.testing.assert_allclose(tab["WIS_baseline_" + rule], ref["cumulative"].WIS, rtol=1e-12)


@pytest.mark.parametrize("bad", [0, -1, 1.5, True])
def test_simulated_baseline_draw_budget_validation(members, bad):
    (a, _), (b, _) = members
    with pytest.raises(ValueError):
        _compare([a, b], "trend", baseline_draws=bad)
    with pytest.raises(ValueError):
        _pool([a, b], baseline_draws=bad)


@pytest.mark.parametrize("weights", [[1.], [.5, .5], [.2, .8], [1., 0.]])
def test_single_duplicate_and_zero_weight_predictions(weights):
    # First lead has exactly 2.5% mass at zero. The next lead has a median tie.
    d = np.vstack([np.zeros(400), np.r_[np.zeros(10), np.ones(390)], np.arange(400)])
    obs = np.array([[0., 0.], [1., 0.], [2., 199.]])
    qc, qf, p = q.compute_quantiles(obs[:1], d, 2)
    single = np.vstack([qc, qf])
    # All 23 probabilities lie exactly at rank boundaries for 400 draws.
    ref = d[:, np.rint(p * 400).astype(int) - 1]
    np.testing.assert_array_equal(single, ref)
    assert qf[0, 1] == 0 and qf[1, 11] == 199
    curves = [d]
    if len(weights) == 2:
        # Preserve each atom's probability even with different sample counts.
        duplicate = np.tile(d[:, ::-1], 2 if weights[1] == .8 else 1)
        curves.append(duplicate if weights[1] else np.full((3, 17), 1.e6))
    pooled, intervals, _ = q.linear_pool(weights, curves, p, Nens=0)
    np.testing.assert_array_equal(pooled, ref)
    np.testing.assert_array_equal(intervals, ref[:, [11, 1, 21]])

    _, scores = q.scores_from_quantiles(pooled, p, obs, 1, 2)
    direct = q.forecast_scores(d, obs, 1, 2)
    np.testing.assert_allclose(scores, direct["cumulative"][["horizon", "MAE", "MSE", "coverage95", "WIS"]])
    np.testing.assert_array_equal(scores[:, 3], [100., 100.])
    # Absolute and squared errors are 1 then 0, so each cumulative mean halves.
    np.testing.assert_array_equal(scores[:, 1:3], [[1., 1.], [.5, .5]])
    # At y = 0 only the 1% and 2.5% quantiles incur zero loss.
    assert scores[0, 4] == pytest.approx((11.5 - .99 - .975) / 11.5)
    perf = q.compute_forecast_performance(obs[:1], obs, d, d, 2)
    for col, name in enumerate(("MAEF", "MSEF", "PIF"), start=1):
        np.testing.assert_allclose(perf[name][:, 1], scores[:, col])
    # Parameter intervals retain their interpolated quantiles.
    assert q.mquantile(d[1], .025) == pytest.approx(.5)


def test_predictive_quantiles_clamp_and_preserve_unavailable_rows():
    from quantdiffforecast.scoring import predictive_quantiles

    x = [[4., 2., -3., 0.], [np.nan, 1., 2., 3.]]
    levels = [0., .25, .25001, .5, .50001, 1.]
    out = predictive_quantiles(x, levels, clamp_nonneg=False)
    np.testing.assert_array_equal(out[0], [-3., -3., 0., 0., 2., 4.])
    assert np.isnan(out[1]).all()
    np.testing.assert_array_equal(predictive_quantiles(x, levels), np.maximum(out, 0))
    pooled, intervals, _ = q.linear_pool([.2, .8], [x, x], levels, clamp_nonneg=False, Nens=0)
    np.testing.assert_array_equal(pooled, out)
    assert np.isnan(intervals[1]).all()


def test_single_member_preserves_runner_outputs(members):
    (a, s), _ = members
    e = _pool([a])
    cols = ["median", "LB", "UB", "model_median", "predictive_median", "point_forecast"]
    np.testing.assert_array_equal(e["forecast"][0][cols], s.forecast_table[cols])
    cols = ["MAE", "MSE", "Coverage 95%PI", "WIS"]
    np.testing.assert_allclose(e["performanceF_ens_byhorizon"][0][cols], s.performance_forecasting[cols])
    np.testing.assert_allclose(e["performanceF_ens"][0], e["performanceF_models"][0, :, 0])


def test_weights_rescore_saved_draws_instead_of_using_old_calibration_scores(tmp_path):
    a, sa = _save(tmp_path, "A", 5)
    b, sb = _save(tmp_path, "B", 8)
    # Emulate a saved forecast with a calibration score from a different convention.
    path = tmp_path / forecast_member_name(a, 0, 1, 1, W, H)
    with np.load(path, allow_pickle=False) as saved:
        fields = dict(saved)
    fields["WISCSS"] = np.array([10000.])
    np.savez_compressed(path, **fields)
    expected = np.array([s.performance_calibration["WIS"].iloc[0] for s in (sa, sb)])
    pool = _pool([a, b], "inverse_calibration_wis")
    np.testing.assert_allclose(pool["weights"][0], (1 / expected) / (1 / expected).sum())
    audit = pd.read_csv(next(tmp_path.glob("ensemble-weights-*.csv")))
    np.testing.assert_allclose(audit.calibration_wis, expected)


def test_cumulative_scores_agree_exactly_over_long_horizons():
    rng = np.random.default_rng(0)
    draws = rng.gamma(8, 2, (53, 240))
    obs = np.c_[np.arange(53), rng.gamma(8, 2, 53)]
    cal = obs[:20]
    qc, qf, levels = q.compute_quantiles(cal, draws, 33)
    pooled, _, _ = q.linear_pool([1], [draws], levels, Nens=0)
    np.testing.assert_array_equal(pooled, np.vstack([qc, qf]))
    _, scores = q.scores_from_quantiles(pooled, levels, obs, 20, 33)
    direct = q.forecast_scores(draws, obs, 20, 33)["cumulative"]
    perf = q.compute_forecast_performance(cal, obs, draws, draws, 33)
    _, wis = q.compute_wis(cal, obs, draws, 33)
    np.testing.assert_array_equal(scores[:, 1:], direct[["MAE", "MSE", "coverage95", "WIS"]])
    np.testing.assert_array_equal(scores[:, 1:], np.column_stack(
        [perf["MAEF"][:, 1], perf["MSEF"][:, 1], perf["PIF"][:, 1], wis[:, 1]]))


def test_inconsistent_saved_baseline_history_is_rejected(tmp_path):
    a, _ = _save(tmp_path, "A", 5)
    b, _ = _save(tmp_path, "B", 8)
    path = tmp_path / forecast_member_name(b, 0, 1, 1, W, H)
    with np.load(path, allow_pickle=False) as saved:
        fields = dict(saved)
    fields["data1"][4, 1] += 1
    np.savez_compressed(path, **fields)
    with pytest.raises(ValueError, match="different data"):
        _compare([a, b], "trend")
    with pytest.raises(ValueError, match="different data"):
        _pool([b, a])
