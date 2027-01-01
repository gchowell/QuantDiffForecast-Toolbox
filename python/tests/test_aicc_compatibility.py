"""Akaike weights compare joint fits, even when pooling just one forecast series."""
import numpy as np
import pytest

import quantdiffforecast as q
from quantdiffforecast.runners import forecast_member_name


W, H = 10, 4


def _growth(t, x, p, extra):
    return np.array([p[0], 6 * p[0]])


def _reordered(t, x, p, extra):
    return np.array([6 * p[0], p[0]])


def _data():
    t = np.arange(W + H)
    return np.column_stack([t, 10 + 3*t + t % 2, np.where(t == 0, 5, 18)])


def _save(tmp_path, name, data, *, method=1, fix_initial=1, reordered=False):
    n = data.shape[1] - 1
    states = q.Vars(["level", "counter"], [10, 5], [0, 1][:n], [0, 1][:n])
    if reordered:
        states = q.Vars(["counter", "level"], [5, 10], [1, 0], [0, 1])
    options = q.Options(
        cadfilename1=name, caddisease="test", datatype="counts", method1=method, dist1=1,
        numstartpoints=1, B=5, model=q.Model(_reordered if reordered else _growth, name),
        params=q.Params(["rate"], [1], [5], [3], [0], fixI0=fix_initial), vars=states,
        windowsize1=W, forecastingperiod=H, input_dir=str(tmp_path), output_dir=str(tmp_path))
    np.savetxt(options.input_path(), data)
    result = q.run_forecasting(options, seed=12, plot=False, verbose=False)
    return options, result.AICcs["AICc"].iloc[-1]


def _pool(a, b, rule):
    return q.run_ensemble([a, b], ["A", "B"], rule, W, H, "pool", plot=False, verbose=False)


@pytest.mark.parametrize("change", ["initial", "extra_series", "other_series", "target", "time"])
def test_akaike_requires_identical_calibration_observations(tmp_path, change):
    data = _data()
    a, _ = _save(tmp_path, "a", data)
    if change == "extra_series":
        data = data[:, :2]
    elif change == "other_series":
        data[3, 2] += 1  # Affects the joint likelihood but not the pooled target.
    elif change == "target":
        data[3, 1] += 1
    elif change == "time":
        data[:, 0] += 1
    b, _ = _save(tmp_path, "b", data, fix_initial=0 if change == "initial" else 1)
    with pytest.raises(q.QuantDiffForecastError, match="Incompatible AICc"):
        _pool(a, b, "akaike")
    assert not list(tmp_path.glob("*-model_name-pool-*.csv"))
    if change in ("initial", "extra_series", "other_series"):
        np.testing.assert_allclose(_pool(a, b, "equal")["weights"], [[0.5, 0.5]])


def test_akaike_compares_fitted_likelihoods_not_bootstrap_noise(tmp_path):
    # Both use Poisson bootstrap draws, but least squares uses a Gaussian density.
    a, _ = _save(tmp_path, "poisson", _data())
    b, _ = _save(tmp_path, "ls", _data(), method=0)
    for rule in (0, 1, "akaike"):
        with pytest.raises(q.QuantDiffForecastError, match="Incompatible AICc"):
            _pool(a, b, rule)
    np.testing.assert_allclose(_pool(a, b, "equal")["weights"], [[0.5, 0.5]])
    for rule in ("inverse_calibration_wis", "softmax_calibration_wis"):
        weights = _pool(a, b, rule)["weights"]
        assert np.all(weights > 0)
        np.testing.assert_allclose(weights.sum(), 1)


@pytest.mark.parametrize("first,second", [(1, 4), (0, 6)], ids=["poisson-nb", "gaussian-laplace"])
def test_akaike_accepts_compatible_likelihoods_and_reordered_states(tmp_path, first, second):
    data = _data()
    a, aicc_a = _save(tmp_path, "a", data, method=first)
    data[W:, 2] += 1  # Held-out values of the other series do not enter either fit.
    b, aicc_b = _save(tmp_path, "b", data, method=second, reordered=True)
    relative = np.exp(-0.5 * (np.array([aicc_a, aicc_b]) - min(aicc_a, aicc_b)))
    for rule in (0, 1, "akaike"):
        pooled = _pool(a, b, rule)
        np.testing.assert_allclose(pooled["weights"][0], relative / relative.sum())


@pytest.mark.parametrize("field", ["data1", "AICcs"])
def test_akaike_verifies_saved_slice_and_origin(tmp_path, field):
    a, _ = _save(tmp_path, "a", _data())
    b, _ = _save(tmp_path, "b", _data())
    file = tmp_path / forecast_member_name(b, 0, 1, 1, W, H)
    with np.load(file, allow_pickle=False) as z:
        arrays = dict(z)
    arrays[field][-1, 0] += 1
    np.savez_compressed(file, **arrays)
    with pytest.raises(q.QuantDiffForecastError, match="Incompatible AICc.*saved calibration"):
        _pool(a, b, "akaike")
    assert not list(tmp_path.glob("ensemble-weights*.csv"))


def test_akaike_checks_all_requested_windows_before_writing(tmp_path):
    data = _data()
    a, _ = _save(tmp_path, "a", data)
    data[W, 2] += 1  # Only in the second requested calibration window.
    b, _ = _save(tmp_path, "b", data)
    with pytest.raises(q.QuantDiffForecastError, match="Incompatible AICc"):
        q.run_ensemble([a, b], ["A", "B"], 1, [W, W + 1], H, "pool", plot=False, verbose=False)
    assert not list(tmp_path.glob("ensemble-weights*.csv"))
    valid = q.run_ensemble([a, b], ["A", "B"], 1, W, H, "pool",
                           tstart=1.0, plot=False, verbose=False)
    np.testing.assert_allclose(valid["weights"], [[0.5, 0.5]])
