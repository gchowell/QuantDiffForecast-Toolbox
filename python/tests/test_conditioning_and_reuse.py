"""Regression checks for conditional count inference and verified forecast reuse."""

import numpy as np
import pytest
from scipy.special import gammaln
from scipy.stats import nbinom, poisson

import quantdiffforecast as q
from quantdiffforecast.examples import options_forecast_SEIR_flu1918_dist1_3
from quantdiffforecast.provenance import forecast_config


@pytest.mark.parametrize("method", [1, 3, 4, 5])
@pytest.mark.parametrize("fixed", [False, True])
def test_full_likelihood_matches_independent_pmf(method, fixed):
    # Two serialized series, three observations per series. The first observed
    # state of each is either fixed from its observation or estimated freely.
    y = np.array([4, 3, 6, 9, 7, 11])
    mu = np.array([4., 5., 6., 9., 8., 10.])
    if not fixed:
        mu[[0, 3]] = [4.5, 8.5]
    alpha, d = 1.4, 1.3
    if method == 1:
        logp = poisson.logpmf(y, mu)
    else:
        power = {3: 1., 4: 2., 5: d}[method]
        size = mu ** (2 - power) / alpha
        logp = nbinom.logpmf(y, size, size / (size + mu))
    keep = np.array([not fixed, True, True] * 2)
    f = q.objective_value(mu, y, method, alpha, d, 2, fixed)
    adj = q.aicc_count_adjustment(method, y, 2, fixed, alpha, d)
    assert adj == pytest.approx(gammaln(y[keep] + 1).sum())
    assert f + adj == pytest.approx(-logp[keep].sum())


def test_forecast_reuse(tmp_path):
    o = options_forecast_SEIR_flu1918_dist1_3().copy(output_dir=str(tmp_path), B=6)
    data = np.loadtxt(o.input_path())
    np.savetxt(tmp_path / "flu.txt", data)
    o.input_dir, o.cadfilename1 = str(tmp_path), "flu"
    fixed = o.copy()
    fixed.params.fixed[0] = 1
    fixed.params.initial[0] = 0.30

    def compare(members, run=False):
        return q.compare_forecasts(members, [[1, 17]], 10, run=run, seed=1,
                                   labels=[f"member {k}" for k in range(len(members))],
                                   save=False, verbose=False)

    with pytest.raises(ValueError, match="distinct model.name"):
        compare([o, fixed], run=True)
    assert not list(tmp_path.glob("Forecast-ODEModel-*.npz"))

    q.run_forecasting(o, 1, 1, 17, 10, seed=1, plot=False, verbose=False)
    with pytest.raises(ValueError, match="different inputs"):
        compare([fixed], run=True)
    with pytest.raises(ValueError, match="different inputs"):
        q.run_ensemble([fixed], ["fixed"], -1, 17, 10, "pool", plot=False, verbose=False)

    with pytest.raises(ValueError, match="different inputs.*bootstrap"):
        compare([o.copy(B=o.B + 1)])

    # Explicit model names create independent fits and retain both sets of draws.
    fixed.model.name = "SEIR fixed beta"
    result = compare([o, fixed], run=True)
    paths = [tmp_path / name for name in result["files"][0]]
    assert paths[0] != paths[1]
    for path, score in zip(paths, result["summary"].WIS):
        forecast = q.load_forecast(path)
        direct = q.forecast_scores(forecast["forecast2"], data, 17, 10)["perHorizon"]
        assert score == pytest.approx(direct.WIS.mean())
    assert result["summary"].WIS.iloc[1] > result["summary"].WIS.iloc[0]
    np.testing.assert_array_equal(compare([o, fixed])["summary"].WIS, result["summary"].WIS)

    data[8, 1] += 1
    np.savetxt(tmp_path / "flu.txt", data)
    with pytest.raises(ValueError, match="different inputs.*data"):
        compare([o])
    # A legacy file has no reliable identifier, even if its name matches.
    np.savez(paths[0], forecast2=np.ones((27, 1)))
    with pytest.raises(ValueError, match="Unverified forecast"):
        compare([o])


def test_initial_condition_closure_changes_config():
    def initial_function(infectious):
        return lambda p, x0, v: [p[3] - infectious, 0, infectious, 0, x0]
    o = options_forecast_SEIR_flu1918_dist1_3()
    data = np.loadtxt(o.input_path())
    o.vars.initialFcn = initial_function(4)
    signature = forecast_config(o, data)
    assert forecast_config(o.copy(), data.copy()) == signature
    o.vars.initialFcn = initial_function(8)
    assert forecast_config(o, data) != signature
