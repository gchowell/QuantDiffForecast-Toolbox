"""Shared regression for WIS computed from the predictive quantiles issued on disk."""
import numpy as np

from quantdiffforecast.scoring import compute_quantiles as quantiles, compute_wis as score


def test_issued_wis_and_distinct_leads():
    data = np.array([[0, 0], [1, 0], [2, 1]], dtype=float)
    draws = np.array([[-3, -2, -1, 0, 1], [-3, -2, -1, 0, 1], [0, 0, 0, 0, 0]], dtype=float)
    cal = data[:1]
    _, issued, levels = quantiles(cal, draws, 2)
    calibration, through = score(cal, data, draws, 2)[:2]
    assert issued[0, 11] == 0
    # Independent WIS definition using eleven central interval scores and the issued median.
    y = data[1:, 1, None]
    alpha = 2 * levels[:11]
    lower, upper = issued[:, :11], issued[:, :11:-1]
    intervals = upper - lower + 2 / alpha * (np.maximum(lower-y, 0) + np.maximum(y-upper, 0))
    oracle = (0.5 * abs(y[:, 0]-issued[:, 11]) + np.sum(alpha/2 * intervals, axis=1)) / 11.5
    # The forecast is positive only at p > 0.8 under the inverse empirical CDF.
    first = (0.15 + 0.10 + 0.05 + 0.025 + 0.01) / 11.5
    np.testing.assert_allclose(oracle, [first, 1.0], atol=1e-14, rtol=0)
    np.testing.assert_allclose(calibration, first, atol=1e-14, rtol=0)
    np.testing.assert_allclose(through[:, 1], np.cumsum(oracle) / [1, 2], atol=1e-14, rtol=0)
    from quantdiffforecast.scoring import forecast_scores
    result = forecast_scores(draws, data, 1, 2, baseline_draws=draws)["perHorizon"]
    np.testing.assert_array_equal(result["median"], [0., 0.])
    np.testing.assert_array_equal(result["abs_error"], [0., 1.])
    for name in ("WIS", "WIS_baseline"):
        np.testing.assert_allclose(result[name + "_at_lead"], oracle)
        np.testing.assert_allclose(result[name + "_through_lead"], [first, (first + 1) / 2])


def test_clip_negative_empirical_quantiles():
    data = np.array([[0., 0.], [1., 0.]])
    draws = np.tile([-4., -2., -1., 3., 8.], (2, 1))
    _, issued, levels = quantiles(data[:1], draws, 1)
    np.testing.assert_allclose(issued[0, np.isclose(levels, 0.60)], 0.0)
    np.testing.assert_allclose(issued[0, np.isclose(levels, 0.65)], 3.0)
    expected = 2 * np.mean((1 - levels) * issued[0])
    np.testing.assert_allclose(score(data[:1], data, draws, 1)[1][0, 1], expected)
