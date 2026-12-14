"""v2.2.0: observation-noise guards, the method 5 likelihood, the search-scale default and the
solver tolerances. The first two blocks use the numbers of qdfTestNoiseAndLikelihood.m."""
import math
import os

import numpy as np
import pytest

import quantdiffforecast as q
from quantdiffforecast import core
from quantdiffforecast.core import objective_value
from quantdiffforecast.noise import add_error_structure

MU = np.array([0.4, 3.7, 21, 160, 2300, 41000.0])
Y = np.array([1, 2, 30, 141, 2500, 39000.0])


def reference(mu, y, alpha, d):
    """The method 5 objective summed without subtracting large numbers (integer counts)."""
    total = []
    for mui, yi in zip(mu, y):
        v = alpha * mui ** (d - 1)
        m = mui / v
        rising = math.fsum(math.log1p(j / m) for j in range(int(yi)))
        total.append(rising + yi * math.log(mui) - yi * math.log1p(v) - mui * math.log1p(v) / v)
    return -math.fsum(total)


def test_method5_likelihood_against_the_reference():
    worst = 0.0
    for alpha in (1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 0.01, 1, 50):
        for d in (0.6, 1, 1.5, 2, 3, 5):
            worst = max(worst, abs(objective_value(MU, Y, 5, alpha, d) - reference(MU, Y, alpha, d)))
    # the former form was off by 1 at alpha = 1e-8 and by 1e-2 at alpha = 1e-6 here
    assert worst < 1e-8


def test_method5_limits():
    pois = objective_value(MU, Y, 1, 1, 1)
    for alpha in (1e-10, 1e-12, 1e-14):
        assert abs(objective_value(MU, Y, 5, alpha, 1.5) - pois) < 1e-5      # Poisson limit
    assert abs(objective_value(MU, Y, 5, 0.7, 1) - objective_value(MU, Y, 3, 0.7, 1)) < 1e-8    # d = 1: method 3
    assert abs(objective_value(MU, Y, 5, 0.05, 2) - objective_value(MU, Y, 4, 0.05, 1)) < 1e-8  # d = 2: method 4
    z = objective_value([5, 8, 12], [5, 0, 14], 5, 0.3, 1.4, 1, True)       # zero count, fixed first observation
    assert abs(z - reference([8, 12], [0, 14], 0.3, 1.4)) < 1e-10


def test_noise_without_overdispersion_is_poisson():
    yi = np.cumsum([4, 9, 0, 25, 60, 140, 0.0004, 300.0])
    M = 400
    for factor1 in (1, 0.7):
        draws = add_error_structure(yi, M, 2, factor1, 1, np.random.default_rng(3))
        assert draws.shape == (8, M) and np.isfinite(draws).all() and np.all(draws[0] == yi[0])
        assert np.all(draws[1:] == np.round(draws[1:])) and np.all(draws >= 0)
        assert abs(draws[5].mean() - 140) < 4 * math.sqrt(140 / M)
        assert abs(draws[5].var(ddof=1) / 140 - 1) < 0.3
    draws = add_error_structure(yi, M, 2, 3, 1, np.random.default_rng(3))   # over-dispersed: VAR = 3*mean
    assert abs(draws[5].var(ddof=1) / (3 * 140) - 1) < 0.3
    # alpha*mean**(d-1) below rounding error: the Poisson limit instead of an error or NaN
    draws = add_error_structure(np.cumsum([2, 0.001, 0.002, 5.0]), M, 5, 1e-8, 5, np.random.default_rng(3))
    assert np.isfinite(draws).all()


def test_noise_draws_of_ordinary_cases_are_unchanged():
    # With over-dispersion everywhere the random numbers are those of the earlier code.
    yi = np.cumsum([4, 9, 3, 25, 60, 140.0])
    mean1 = np.abs(np.diff(yi))[:, None] * np.ones((1, 7))
    for dist1, factor1, d, var1 in ((2, 3, 1, mean1 * 3), (3, 0.8, 1, mean1 + 0.8 * mean1),
                                    (4, 0.05, 1, mean1 + 0.05 * mean1**2), (5, 0.02, 1.8, mean1 + 0.02 * mean1**1.8)):
        p1 = mean1 / var1
        expected = np.random.default_rng(9).negative_binomial(mean1 * p1 / (1 - p1), p1)
        draws = add_error_structure(yi, 7, dist1, factor1, d, np.random.default_rng(9))
        np.testing.assert_array_equal(draws[1:], expected)


def test_noise_errors():
    yi = np.cumsum([4, 9, 3, 25.0])
    with pytest.raises(q.QuantDiffForecastError, match="AddErrorStructure:UnsupportedDist"):
        add_error_structure(yi, 2, 9, 1, 1, np.random.default_rng(1))
    with pytest.raises(q.QuantDiffForecastError, match="AddErrorStructure:InvalidDraws"):
        add_error_structure(yi, 2, 0, np.nan, 1, np.random.default_rng(1))


def test_search_scale_and_solver_defaults():
    params = q.Params(label=["r"], LB=[0.01], UB=[1], initial=[0.2], fixed=[0])
    assert params.logscale is True                                           # on unless switched off
    assert q.Params(label=["r"], LB=[0.01], UB=[1], initial=[0.2], fixed=[0], logscale=False).logscale is False
    profile = core.ode_profile()
    assert (profile["RelTol"], profile["AbsTol"], profile["id"]) == (1e-8, 1e-10, "quantdiff-consistent-v2")
    with core.ode_tolerances(1e-6, 1e-8):
        assert core.ode_profile()["RelTol"] == 1e-6
    assert core.ode_profile()["RelTol"] == 1e-8


def test_default_tolerances_resolve_the_objective():
    # Bundled 1918 influenza series, first 17 observations, SEIR model at the starting values of the
    # quick-start options: the sum of squares against a solve at RelTol 1e-12.
    data = np.loadtxt(os.path.join(os.path.dirname(q.__file__), "data", "curve-flu1918SF.txt"))
    y = data[:17, 1]
    N = 550000.0

    def sse():
        states = core.solve_ode(q.models.SEIR1, np.arange(17.0), np.array([N - 4, 0, 4, 0, 4.0]),
                                np.array([0.76, 1 / 1.9, 1 / 4.1, N]))
        return float(np.sum((np.abs(np.diff(states[:, 4])) - y[1:]) ** 2))

    with core.ode_tolerances(1e-12, 1e-14):
        reference_value = sse()
    with core.ode_tolerances(1e-6, 1e-8):
        former = abs(sse() / reference_value - 1)
    current = abs(sse() / reference_value - 1)
    assert current < 2e-7                 # 2.7e-8 when written
    assert former > 5 * current           # 2.8e-6 with the tolerances used until v2.1.1
