"""Over-dispersion warning of Poisson fits and the default fitting method.
The first blocks use the numbers of qdfTestOverdispersionCheck.m."""
import warnings

import numpy as np
import pytest

import quantdiffforecast as q
from quantdiffforecast import runners
from quantdiffforecast.examples import options_fit
from quantdiffforecast.noise import check_overdispersion, observation_draws

WARN = "QuantDiffForecast:overdispersion"
MU = 10 * np.exp(0.2 * np.arange(20))
SIGNS = (-1.0) ** np.arange(1, 21)


def known_dispersion(target, mu=MU, signs=SIGNS, dof=18, n_used=19):
    """Residuals s*sqrt(mu)*(-1)^i give phi = s^2*nUsed/dof exactly (first point fixed)."""
    y = mu + np.sqrt(target * dof / n_used) * np.sqrt(mu) * signs
    y[0] = mu[0]
    return y


def overdispersion_warnings(record):
    return [w for w in record if WARN in str(w.message)]


def test_threshold_is_the_chi_square_quantile():
    # chi-square quantiles: 34.8053 (0.99, 18 df), 76.1539 (0.99, 50 df), 28.8693 (0.95, 18 df)
    _, _, info = check_overdispersion(MU, MU, 1, 1, 1)
    assert (info["dof"], info["nUsed"], info["excludedFixed"]) == (18, 19, 1)
    assert info["threshold"] == pytest.approx(34.8053 / 18, abs=1e-4)
    t50 = 10 * np.exp(0.05 * np.arange(52))
    _, _, info50 = check_overdispersion(t50, t50, 1, 1, 1)
    assert info50["dof"] == 50 and info50["threshold"] == pytest.approx(76.1539 / 50, abs=1e-4)
    _, _, info95 = check_overdispersion(MU, MU, 1, 1, 1, level=0.95)
    assert info95["threshold"] == pytest.approx(28.8693 / 18, abs=1e-4) and info95["level"] == 0.95


def test_poisson_like_data_are_not_flagged():
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        flagged, phi, info = check_overdispersion(known_dispersion(1), MU, 1, 1, 1, window=3)
    assert not flagged and phi == pytest.approx(1, abs=1e-10)
    assert info["widthFactor"] == pytest.approx(1, abs=1e-10)
    assert not overdispersion_warnings(rec)


def test_overdispersed_data_are_flagged_with_a_warning():
    with pytest.warns(UserWarning, match=WARN + " - Window 3: "):
        flagged, phi, info = check_overdispersion(known_dispersion(6), MU, 1, 1, 1, window=3)
    assert flagged and phi == pytest.approx(6, abs=1e-10)
    assert info["widthFactor"] == pytest.approx(np.sqrt(6), abs=1e-10)
    # warn=False returns the same verdict silently
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        assert check_overdispersion(known_dispersion(6), MU, 1, 1, 1, warn=False)[0]
    assert not overdispersion_warnings(rec)


@pytest.mark.parametrize("step, expected", [(-0.01, False), (0.01, True)])
def test_just_below_and_just_above_the_threshold(step, expected):
    y = known_dispersion(34.8053 / 18 + step)
    assert check_overdispersion(y, MU, 1, 1, 1, warn=False)[0] is expected


def test_two_series_exclude_both_fixed_first_points():
    mu2 = np.concatenate([MU, 3 * MU])
    y2 = mu2 + np.sqrt(6 * 36 / 38) * np.sqrt(mu2) * np.concatenate([SIGNS, SIGNS])
    y2[[0, 20]] = mu2[[0, 20]]
    flagged, phi, info = check_overdispersion(y2, mu2, 2, 2, 1, warn=False)
    assert flagged and phi == pytest.approx(6, abs=1e-10)
    assert (info["excludedFixed"], info["nUsed"], info["dof"]) == (2, 38, 36)


def test_too_few_points_give_no_estimate_and_no_warning():
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        flagged, phi, info = check_overdispersion([4, 9, 12], [4, 8, 13], 2, 1, 1)
    assert not flagged and np.isnan(phi) and np.isnan(info["threshold"])
    assert not overdispersion_warnings(rec)


def test_invalid_level_is_rejected():
    with pytest.raises(q.QuantDiffForecastError, match="overdispersionLevel"):
        check_overdispersion(MU, MU, 1, 1, 1, level=1.5)


def test_false_alarms_and_detection_on_simulated_counts():
    # 300 datasets of 30 daily counts: Poisson data should be flagged in about 1% of
    # them, negative binomial data with VAR = 6*mean (alpha = 5) in nearly all. The
    # residuals are taken around the true means (numCurveParams = 0), so the dispersion
    # has expectation 6, with standard deviation 0.11 for the mean of 300 datasets.
    rng = np.random.default_rng(7)
    means = 5 * np.exp(0.18 * np.arange(30))
    pois = observation_draws(means, 300, 1, 1, 1, rng, 1, means[:1])
    negb = observation_draws(means, 300, 3, 5, 1, rng, 1, means[:1])
    hits_p = sum(check_overdispersion(pois[:, j], means, 0, 1, 1, warn=False)[0] for j in range(300))
    res_n = [check_overdispersion(negb[:, j], means, 0, 1, 1, warn=False) for j in range(300)]
    assert hits_p / 300 < 0.05
    assert sum(r[0] for r in res_n) / 300 > 0.95
    assert np.mean([r[1] for r in res_n]) == pytest.approx(6, abs=0.6)


def test_default_fit_uses_the_negative_binomial_likelihood():
    o = options_fit()
    assert (o.method1, o.dist1) == (3, 3)
    # same default as the forecast options
    assert q.examples.options_forecast().method1 == 3


def poisson_fit(**changes):
    opts = options_fit().copy(method1=1, dist1=1, B=6, printscreen1=False, **changes)
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        res = q.run_fit(opts, 1, 1, opts.windowsize1, seed=1, verbose=False, plot=False, save=False)
    return res, overdispersion_warnings(rec)


def test_poisson_fit_of_the_1918_series_warns():
    # Reference values shared with qdfTestOverdispersionCheck.m (Octave: ode45 and fminsearch).
    res, warned = poisson_fit()
    assert res.windows[0].P[0] == pytest.approx(0.7718, abs=2e-3)
    assert len(warned) == 1
    message = str(warned[0].message)
    assert "Window 1:" in message and "Pearson dispersion 6.0" in message and "16 points" in message


def test_negative_binomial_fit_does_not_warn():
    opts = options_fit().copy(B=6, printscreen1=False)
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        q.run_fit(opts, 1, 1, 17, seed=1, verbose=False, plot=False, save=False)
    assert not overdispersion_warnings(rec)


def test_poisson_fit_of_poisson_data_does_not_warn():
    # the bundled series simulated from the SEIR model with Poisson noise
    _, warned = poisson_fit(cadfilename1="curve-SEIR-simulated-poisson", windowsize1=30)
    assert not warned


def test_the_check_changes_no_result(monkeypatch):
    with_check, warned = poisson_fit()
    assert warned
    monkeypatch.setattr(runners, "check_overdispersion", lambda *a, **k: (False, np.nan, {}))
    without_check, silent = poisson_fit()
    assert not silent
    a, b = with_check.windows[0], without_check.windows[0]
    assert np.array_equal(a.P, b.P) and np.array_equal(a.Phatss, b.Phatss)
    assert np.array_equal(a.series[0].forecast2, b.series[0].forecast2)
