"""A priori constraints must have the same effect on fitting and inference."""
import numpy as np
import pytest

import quantdiffforecast as q
from quantdiffforecast.config import load_data
from quantdiffforecast.examples import options_forecast_GGM_flu1918
from quantdiffforecast.provenance import check_forecast_config, forecast_config


def _ggm(tmp_path, equal_bounds):
    o = options_forecast_GGM_flu1918().copy(output_dir=str(tmp_path), B=3, numstartpoints=2)
    p = o.params
    p.fixI0 = 1
    p.initial[:] = [0.3, 1.0]
    p.LB[:] = [0.001, 1.0 if equal_bounds else 0.01]
    p.UB[:] = [2.0, 1.0]
    p.fixed[:] = [0, int(not equal_bounds)]
    return o


@pytest.mark.parametrize("forecast", [False, True])
def test_constrained_ggm(tmp_path, forecast):
    windows = []
    for equal_bounds in (True, False):
        o = _ggm(tmp_path, equal_bounds)
        result = (q.run_forecasting if forecast else q.run_fit)(
            o, 1, 1, 17, plot=False, save=False, verbose=False, seed=13)
        w = result.windows[0]
        windows.append(w)
        assert w.fit_diagnostics["nFree"] == 1
        assert w.AICc[3] == 2  # r and residual variance
        assert w.fval == pytest.approx(903.04157, abs=0.01)
        assert w.AICc[0] == pytest.approx(114.85999, abs=0.001)
        assert w.noise["factor1"] == pytest.approx(np.sqrt(w.fval / 15))
    a, b = windows
    np.testing.assert_allclose(a.AICc, b.AICc)
    np.testing.assert_allclose(a.Phatss, b.Phatss)
    np.testing.assert_allclose(a.series[0].forecast2, b.series[0].forecast2)


def test_minimum_window(tmp_path):
    # W=5 gives four informative observations and allows exactly k=2.
    o = _ggm(tmp_path, True)
    q.run_fit(o, 1, 1, 5, seed=13, verbose=False, plot=False, save=False)
    with pytest.raises(q.QuantDiffForecastError, match="AICc needs at least 4"):
        q.run_fit(o, 1, 1, 4, seed=13, verbose=False, plot=False, save=False)


@pytest.mark.parametrize("method,extra", [(0, 1), (1, 0), (3, 1), (4, 1), (5, 2), (6, 1)])
def test_effective_dimension(method, extra):
    p = q.Params(["r", "p", "k"], [0, 1, 5], [2, 1, 8], [2, 1, 6], [0, 0, 1])
    # At the upper endpoint r remains free, p is pinned and k explicitly fixed.
    assert p.free_model.tolist() == [True, False, False]
    count = int(p.free_model.sum())
    for initial in (0, 1, 2):
        k = 1 + initial + extra
        assert q.get_nparams(method, method, count, initial) == k
        assert q.get_aicc(method, method, count, initial, 20, 16)[3] == k


def test_reuse_requires_correct_count_only_for_affected_fits(tmp_path):
    o = _ggm(tmp_path, True)
    cfg = forecast_config(o, load_data(o))
    legacy = cfg.copy()
    del legacy["free_model"]
    with pytest.raises(q.QuantDiffForecastError, match="free_model"):
        check_forecast_config(legacy, cfg, "member")
    # Flagging an already fixed parameter explicitly was always counted correctly.
    o.params.fixed[1] = 1
    assert "free_model" not in forecast_config(o, load_data(o))
