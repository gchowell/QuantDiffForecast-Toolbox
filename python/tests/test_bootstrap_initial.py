"""Regression tests for inference from a noisy initial observation."""
import numpy as np
import pytest

import quantdiffforecast as q
from quantdiffforecast.noise import negative_noise_share, observation_draws
from quantdiffforecast.scoring import mquantile


def _accumulator(t, state, params, extra):
    return np.array([params[0], 0.0])


def _initial_state(params, x0, variables):
    # The unobserved state records the window supplied to this refit.
    return [x0, variables.window.firstObs[0]]


@pytest.mark.parametrize("conditional", [False, True])
def test_poisson_initial_state_refits(tmp_path, conditional):
    y = [20, 9, 8, 12, 10, 12, 8, 13, 11, 8, 10, 11]
    np.savetxt(tmp_path / "counts.txt", np.column_stack([np.arange(len(y)), y]))
    opts = q.Options(
        cadfilename1="counts", caddisease="simulated", datatype="counts", method1=1,
        dist1=1, numstartpoints=1, B=60, model=q.Model(_accumulator, "accumulator"),
        params=q.Params(["slope"], [10], [10], [10], [1], fixI0=0,
                        conditionBootstrapOnFirst=conditional),
        vars=q.Vars(["C", "first count"], [20, 20], [0], [1], initialFcn=_initial_state),
        windowsize1=len(y), input_dir=str(tmp_path), output_dir=str(tmp_path))
    result = q.run_fit(opts, seed=1, plot=False, verbose=False, save=False)
    w = result.windows[0]
    assert result.accepted_bootstrap == opts.B
    # Only the first observation informs X0, so its MLE equals that count.
    np.testing.assert_allclose(w.Ys[1][0], w.Phatss[:, 1], atol=0.04)
    assert w.series[0].data1[0, 1] == 20
    assert w.noise["conditionBootstrapOnFirst"] == conditional
    lo, hi = w.param_estims[1, 1:]
    if conditional:
        np.testing.assert_allclose([lo, hi], [20, 20], atol=0.04)
        assert np.all(w.series[0].forecast2[0] == 20)
    else:
        assert lo < 17 < 23 < hi
        assert np.var(w.series[0].forecast2[0]) > 10


@pytest.mark.parametrize("dist,scale", [(0, 2), (1, 1), (2, 2), (3, 1), (4, .2),
                                        (5, .5), (6, 2)])
def test_first_draw_per_series(dist, scale):
    means = np.array([[12, 35], [8, 4], [5, 9]])
    rng = np.random.default_rng(17)
    free = observation_draws(means, 600, dist, scale, 1.5, rng, 2)
    fixed = observation_draws(means, 600, dist, scale, 1.5, rng, 2, [11, 31])
    np.testing.assert_allclose(free[[0, 3]].mean(axis=1), [12, 35], rtol=.1)
    assert (free[[0, 3]].std(axis=1) > 0).all()
    assert (fixed[0] == 11).all() and (fixed[3] == 31).all()
    assert (fixed[[1, 2, 4, 5]].std(axis=1) > 0).all()


def test_initial_mean_coverage():
    # The exact refit for this accumulator is X0*=first count*, so simulating
    # only that sufficient statistic gives the same bootstrap law as a full fit.
    rng = np.random.default_rng(2026)
    observed = rng.poisson(20, size=2000)
    covered = 0
    for count in observed:
        refits = observation_draws([count], 500, 1, 1, 1, rng)
        lo, hi = mquantile(refits, [.025, .975])
        covered += lo <= 20 <= hi
    assert .90 < covered / len(observed) < .98
    assert np.mean(observed == 20) < .15  # coverage if the first count is frozen


def test_negative_noise_diagnostic_counts_first_rows():
    means = [1., 10., 2., 12.]
    free_share, free = negative_noise_share(means, 2., 0, 2, False)
    fixed_share, fixed = negative_noise_share(means, 2., 0, 2, True)
    assert free["nPoints"] == 4 and fixed["nPoints"] == 2
    assert free_share > fixed_share
