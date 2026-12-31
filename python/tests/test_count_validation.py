"""Counts are validated before model fitting, aggregation and saved forecast reuse."""
import numpy as np
import pytest

import quantdiffforecast as q
from quantdiffforecast.config import check_negative_data


@pytest.mark.parametrize("method", [1, 3, 4, 5])
def test_counts_and_fixed_states(method):
    # The first value of each series can be a fixed state. Model means may be fractional.
    y = np.array([.25, 0., 3., .1, 5., 6.])
    mu = y + .25
    assert np.isfinite(q.objective_value(mu, y, method, .5, 1.4, 2, True))
    assert np.isfinite(q.aicc_count_adjustment(method, y, 2, True))
    with pytest.raises(q.QuantDiffForecastError, match="InvalidCount"):
        q.objective_value(mu, y, method, .5, 1.4, 2, False)
    y[-1] = 3.5
    with pytest.raises(q.QuantDiffForecastError, match="InvalidCount"):
        q.objective_value(mu, y, method, .5, 1.4, 2, True)
    with pytest.raises(q.QuantDiffForecastError, match="InvalidCount"):
        q.aicc_count_adjustment(method, y, 2, True)


@pytest.mark.parametrize("method", [0, 6])
def test_continuous_observations(method):
    data = np.array([[0, 2.8], [1, -1.5], [2, 4.2]])
    check_negative_data(method, data, [1, 2], horizon=1)
    assert np.isfinite(q.objective_value([1.5, .81, 4.2], data[:, 1], method, 0, 1))


@pytest.mark.parametrize("method", [1, 3, 4, 5])
def test_calibration_and_known_targets(tmp_path, method):
    opts = q.examples.options_forecast_EXP_flu1918_dist1_3().copy(
        method1=method, dist1=method, input_dir=str(tmp_path), output_dir=str(tmp_path))
    for row, value in [(1, -1.), (2, .75), (7, np.nan), (11, -2.), (12, 3.5), (13, np.inf)]:
        data = np.c_[np.arange(14), np.arange(14) + 2.]
        data[0, 1] = .25
        data[row-1, 1] = value
        np.savetxt(opts.input_path(), data)
        # Row 2 is conditioned in window 2 but informative in window 1.
        with pytest.raises(q.QuantDiffForecastError, match=rf"row {row} \(time {row-1}\), series 1:"):
            q.run_forecasting(opts, 1, 2, 9, 3, verbose=False, plot=False, save=False)


def test_multiseries_pending_targets():
    data = np.array([[10, .5, .2], [11, 2, 1], [12, np.nan, 0], [13, 5, np.nan], [14, 3, 1.25]])
    check_negative_data(1, data, [1, 2], fix_initial=True, horizon=2)
    with pytest.raises(q.QuantDiffForecastError, match=r"row 15 \(time 14\), series 2: 1.25"):
        check_negative_data(1, data, [1, 2], fix_initial=True, horizon=3, row_offset=10)
    with pytest.raises(q.QuantDiffForecastError, match=r"row 3 .*series 1"):
        check_negative_data(1, data, [1, 2, 3], fix_initial=True, horizon=1)


def test_saved_counts_checked_before_aggregation(tmp_path):
    opts = q.examples.options_forecast_EXP_flu1918_dist1_3().copy(
        method1=1, dist1=1, B=3, numstartpoints=1, input_dir=str(tmp_path), output_dir=str(tmp_path))
    opts.params.fixed[0] = 1
    np.savetxt(opts.input_path(), np.c_[np.arange(12), [10.5, 2, 2, 4, 5, 5, 6, 7, 8, 8, 11, np.nan]])
    q.run_forecasting(opts, 1, 1, 10, 2, seed=2, plot=False, verbose=False)
    path = next(tmp_path.glob("Forecast-ODEModel-*.npz"))
    with np.load(path) as saved:
        original = dict(saved)
    # Two invalid observations can sum to a valid count. Catch them before pooling.
    original["datalatest"][-2:, 1] = [1.5, 2.5]
    np.savez_compressed(path, **original)
    with pytest.raises(q.QuantDiffForecastError, match=r"row 11 .*series 1: 1.5"):
        q.compare_forecasts([opts], [[1, 10]], 2, aggregate=2, verbose=False)
    with pytest.raises(q.QuantDiffForecastError, match=r"row 11 .*series 1: 1.5"):
        q.run_ensemble([opts], ["a"], -1, 10, 2, "pool", plot=False, verbose=False)
