"""Port of qdfTestForecastScores.m: per-horizon scores against the reference
values the MATLAB test uses (computed independently with Python/SciPy)."""
import numpy as np
import pytest

from quantdiffforecast import (baseline_forecast, compute_forecast_performance, compute_wis,
                               forecast_scores)

z = np.linspace(-2.5, 2.5, 201)
mu = np.array([10, 12, 15, 20, 26, 36, 45, 3, 70, 90, 115], float)[:, None]
draws = mu + 1.5 * np.sqrt(mu) * z
obs = np.array([10, 11, 16, 19, 27, 40, 44, 0, 60, 130, 100], float)
datalatest = np.column_stack([np.arange(11.0), obs])
nCalib, H = 5, 6
data1 = datalatest[:nCalib]
# Independent reference: select sorted value ceil(p*n) at each probability,
# then combine the 11 central interval scores and the absolute median error.
refWIS = np.array([3.685630434782608, 3.799562056248261, 1.496484520408203,
                   6.091194290134399, 25.420490710710006, 8.471596596124051])
refLog = np.array([0.103165197214582, 0.085516832225490, 0.596039373165060,
                   0.089316254581027, 0.231131491138729, 0.075735002008038])
refAgg3 = np.array([8.08544393940365, 17.025734492615094])
refAgg6 = 24.738697080082094
refBase = np.array([3.635460869565217, 3.221174759802973, 5.270526369306602,
                    3.791205908421724, 41.336392568567994, 4.934046801297022])
refRel = 0.7873596673166473
tol = 1e-8
S = forecast_scores(draws, datalatest, nCalib, H)
P = S["perHorizon"]


def test_1_running_means_equal_existing_scores():
    perf = compute_forecast_performance(data1, datalatest, draws, draws, H)
    _, WISF = compute_wis(data1, datalatest, draws, H)
    c = S["cumulative"]
    assert np.allclose(c["MAE"], perf["MAEF"][:, 1], atol=1e-9)
    assert np.allclose(c["MSE"], perf["MSEF"][:, 1], atol=1e-9)
    assert np.allclose(c["coverage95"], perf["PIF"][:, 1], atol=1e-9)
    assert np.allclose(c["WIS"], WISF[:, 1], atol=1e-9)


def test_2_per_horizon_wis():
    assert np.max(np.abs(P["WIS"] - refWIS) / refWIS) < tol
    assert np.max(np.abs(P["WIS_log"] - refLog) / refLog) < tol


def test_3_coverage_and_summary():
    assert list(P["cover50"]) == [1, 1, 1, 1, 0, 1]
    assert list(P["cover95"]) == [1, 1, 1, 1, 0, 1]
    assert list(P["observed"]) == [40, 44, 0, 60, 130, 100]
    assert np.allclose(P["median"], [36, 45, 3, 70, 90, 115], atol=1e-9)
    s = S["summary"]
    assert s["nScored"] == 6
    assert abs(s["WIS"] - 8.160826434734588) < 1e-8
    assert abs(s["coverage95"] - 500 / 6) < 1e-9
    assert abs(s["MAE"] - 73 / 6) < 1e-9


def test_4_blocks_of_three():
    T = forecast_scores(draws, datalatest, nCalib, H, aggregate=3)["perHorizon"]
    assert len(T) == 2 and list(T["observed"]) == [84, 290]
    assert np.allclose(T["median"], [84, 275], atol=1e-9)
    assert list(T["step_from"]) == [1, 4] and list(T["step_to"]) == [3, 6]
    assert np.max(np.abs(T["WIS"] - refAgg3) / refAgg3) < tol


def test_5_total_over_horizon():
    T6 = forecast_scores(draws, datalatest, nCalib, H, aggregate=6)["perHorizon"]
    Td = forecast_scores(draws[nCalib:].sum(0)[None, :], np.array([[0, 374.0]]), 0, 1)["perHorizon"]
    T4 = forecast_scores(draws, datalatest, nCalib, H, aggregate=4)["perHorizon"]
    assert T6["observed"][0] == 374 and abs(T6["WIS"][0] - refAgg6) < tol * refAgg6
    assert abs(Td["WIS"][0] - T6["WIS"][0]) < 1e-9
    assert abs(T6["abs_error"][0] - 15) < 1e-9 and abs(P["abs_error"].sum() - 73) < 1e-9
    assert len(T4) == 1 and T4["observed"][0] == 144
    with pytest.raises(ValueError, match="aggregate"):
        forecast_scores(draws, datalatest, nCalib, H, aggregate=7)


def test_6_relative_wis():
    same = forecast_scores(draws, datalatest, nCalib, H, baseline_draws=draws)
    assert np.all(same["perHorizon"]["relWIS"] == 1) and same["summary"]["relWIS"] == 1
    Sb = forecast_scores(draws, datalatest, nCalib, H, baseline_draws=0.8 * draws + 5)
    assert np.max(np.abs(Sb["perHorizon"]["WIS_baseline"] - refBase) / refBase) < tol
    assert abs(Sb["summary"]["relWIS"] - refRel) < tol


def test_7_perfect_forecast():
    yP = np.array([5.0, 0, 120])
    Sp = forecast_scores(np.tile(yP[:, None], (1, 50)), np.column_stack([np.arange(3.0), yP]), 0, 3)
    assert np.all(Sp["perHorizon"]["WIS"] == 0) and np.all(Sp["perHorizon"]["WIS_log"] == 0)
    assert Sp["summary"]["coverage50"] == 100 and Sp["summary"]["coverage95"] == 100
    assert Sp["summary"]["MAE"] == 0


def test_8_horizons_beyond_the_data():
    T = forecast_scores(draws, datalatest[:nCalib + 4], nCalib, H)
    t = T["perHorizon"]
    assert np.all(np.isfinite(t["WIS"][:4])) and np.all(np.isnan(t["WIS"][4:]))
    assert np.all(np.isnan(t["WIS_log"][4:])) and np.all(np.isnan(t["cover95"][4:]))
    assert T["summary"]["nScored"] == 4 and abs(T["summary"]["WIS"] - refWIS[:4].mean()) < 1e-8


def test_9_legacy_flat_baseline():
    bd, _ = baseline_forecast(data1, H, "flat_legacy", 400, 1)
    Sf = forecast_scores(draws, datalatest, nCalib, H, baseline_draws=bd)
    assert np.all(Sf["perHorizon"]["WIS_baseline"] > 0)
    assert np.max(np.abs(np.median(bd[nCalib:], axis=1) - obs[nCalib - 1])) < 1e-9
    assert np.isfinite(Sf["summary"]["relWIS"])


def test_empirical_baseline_window_grid_and_short_history():
    y = np.array([5, 8, 11, 0, 3, 7, 2, 12, 3], float)
    cal = np.column_stack((np.arange(len(y)), y))
    draws, info = baseline_forecast(cal, 4, window=3)
    assert info["window"] == 3 and draws.shape == (13, 200)
    np.testing.assert_allclose(info["point"], y[-3:].mean())
    probabilities = (np.arange(200) + 0.5) / 200
    for h in (1, 2):  # 6 and 5 eligible origins, respectively
        err = [y[t + h] - y[t-2:t+1].mean() for t in range(2, len(y)-h)]
        expected = np.maximum(0, info["point"][0] + np.quantile(np.r_[err, -np.array(err)], probabilities, method="hazen"))
        np.testing.assert_allclose(draws[len(y)+h-1], expected)
    np.testing.assert_array_equal(draws[-3], draws[-2])
    np.testing.assert_array_equal(draws[-3], draws[-1])
    np.testing.assert_array_equal(draws, baseline_forecast(cal, 4, window=3, seed=17)[0])
    short, info = baseline_forecast(cal[:3], 2, window=7)
    assert info["window"] == 3 and np.all(info["point"] == 8) and np.isnan(short[3:]).all()
    scores = forecast_scores(short, cal[:5], 3, 2)
    assert scores["perHorizon"][["WIS","cover95"]].isna().all().all()


def test_baseline_forecasts_origin_aligned_totals():
    from quantdiffforecast.baseline import empirical_targets
    y = np.r_[999, 888, np.arange(1, 64)]
    levels, draws, used = empirical_targets(y, 17, window=7, aggregate=7)
    block_totals = y[2:].reshape(9, 7).sum(axis=1)
    expected, _ = baseline_forecast(np.column_stack((np.arange(9), block_totals)), 2)
    assert used == 1 and draws.shape == (2,200)
    np.testing.assert_equal(levels, np.repeat(block_totals[-1], 2))
    np.testing.assert_equal(draws, expected[-2:])


def test_perfect_baseline_has_zero_wis_and_undefined_ratio():
    y = np.full((14, 200), 7.0)
    obs = np.column_stack((np.arange(14),y[:,0]))
    scores = forecast_scores(y, obs, 12, 2, baseline_draws=y)
    assert scores["summary"]["WIS_baseline"] == 0
    assert np.isnan(scores["summary"]["relWIS"]) and scores["perHorizon"].relWIS.isna().all()
