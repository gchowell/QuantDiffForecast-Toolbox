"""Observation noise: AddErrorStructure.m, estimatePearsonDispersion.m,
estimateLaplaceScale.m and quantdiffNegativeNoiseShare.m.

MATLAB's normrnd/poissrnd/nbinrnd/rand used the global random stream; here
every function takes a numpy ``Generator`` explicitly. numpy's
``negative_binomial(n, p)`` has the same (r, p) parameterization as
MATLAB's ``nbinrnd(r, p)`` (failures before the r-th success).
"""
from __future__ import annotations

import math
import warnings

import numpy as np
from scipy.special import gammaincinv

from .config import QuantDiffForecastError


def add_error_structure(yi, M, dist1, factor1, d, rng):
    """Draw M noisy observation curves around a fitted curve.

    yi is the *cumulative* curve for a single series, so the
    increments diff(yi) are the fitted observations. Row 0 of every draw is
    yi[0] (the first observation is never perturbed). Returns len(yi) x M.
    """
    yi = np.asarray(yi, dtype=float).ravel()
    n = yi.size
    curves = np.zeros((n, M))
    curves[0, :] = yi[0]
    if n < 2 or M == 0:
        return curves
    inc = np.diff(yi)[:, None] * np.ones((1, M))
    lam = np.abs(inc)
    if dist1 == 0:
        draws = rng.normal(inc, factor1)
    elif dist1 == 1:
        draws = rng.poisson(lam)
    elif dist1 in (2, 3, 4, 5):
        # Zero means are point masses, including in the overdispersed models.
        mean1 = lam
        if dist1 == 2:
            var1 = mean1 * factor1
        elif dist1 == 3:
            var1 = mean1 + mean1 * factor1
        elif dist1 == 4:
            var1 = mean1 + factor1 * mean1 ** 2
        else:
            powers = np.power(mean1, d, out=np.zeros_like(mean1), where=mean1 > 0)
            var1 = mean1 + factor1 * powers
        # Without over-dispersion (VAR <= mean, up to rounding) the negative binomial
        # has an infinite or negative size: draw its limit, the Poisson, there (v2.2.0,
        # as in AddErrorStructure.m). Every other element is drawn as before.
        over = var1 > mean1 * (1 + 1e-10)
        if np.all(over):
            p1 = mean1 / var1
            r1 = mean1 * p1 / (1 - p1)
            draws = rng.negative_binomial(r1, p1).astype(float)
        else:
            draws = np.zeros_like(lam)
            poisson = ~over & (mean1 != 0)
            draws[poisson] = rng.poisson(mean1[poisson])
            if np.any(over):
                p1 = mean1[over] / var1[over]
                r1 = mean1[over] * p1 / (1 - p1)
                draws[over] = rng.negative_binomial(r1, p1)
    elif dist1 == 6:
        U = rng.random(lam.shape) - 0.5
        draws = lam - factor1 * np.sign(U) * np.log(1 - 2 * np.abs(U))
    else:
        raise QuantDiffForecastError(
            f"QuantDiffForecast:AddErrorStructure:UnsupportedDist: dist1 = {dist1} is not supported; use 0 to 6.")
    if not np.all(np.isfinite(draws)):
        raise QuantDiffForecastError(
            "QuantDiffForecast:AddErrorStructure:InvalidDraws: non-finite draws were generated "
            f"(dist1 = {dist1}, factor1 = {factor1}). Check the fitted curve and the noise parameters.")
    curves[1:, :] = draws
    return curves


def observation_draws(means, M, dist1, factor1, d, rng, n_series=1, first_observed=None):
    """Draw stacked time blocks, optionally conditioning on one initial value per series."""
    means = np.asarray(means, dtype=float).reshape((-1, n_series), order="F")
    blocks = []
    for series in range(n_series):
        cumulative = np.cumsum(means[:, series])
        if first_observed is None:
            # The legacy sampler draws only increments following the initial level.
            block = add_error_structure(np.r_[0., cumulative], M, dist1, factor1, d, rng)[1:]
        else:
            block = add_error_structure(cumulative, M, dist1, factor1, d, rng)
            block[0] = first_observed[series]
        blocks.append(block)
    return np.vstack(blocks)


def estimate_pearson_dispersion(ydata, fitcurve, numModelParams, nSeries=1, fixI0=0, minMean=0.5):
    y = np.asarray(ydata, dtype=float).ravel()
    mu = np.asarray(fitcurve, dtype=float).ravel()
    nT = y.size // nSeries
    use = np.isfinite(y) & np.isfinite(mu)
    fixed = np.zeros(y.size, dtype=bool)
    if fixI0:
        fixed[::nT] = True
    small = mu < minMean
    use = use & ~fixed & ~small
    dof = int(use.sum()) - numModelParams
    phi = np.nan if dof < 1 else float(np.sum((y[use] - mu[use]) ** 2 / mu[use]) / dof)
    info = {"nUsed": int(use.sum()), "dof": dof, "minMean": minMean,
            "excludedSmallMean": int((small & ~fixed).sum()), "excludedFixed": int(fixed.sum())}
    return phi, info


def check_overdispersion(ydata, fitcurve, numCurveParams, nSeries=1, fixI0=0, window=None,
                         level=0.99, warn=True):
    """quantdiffCheckOverdispersion.m: is a Poisson fit credible for these counts?

    A Poisson likelihood (method1 = 1) assumes VAR = mean. When the data are
    more variable, the curve estimates are still valid, but the bootstrap
    datasets are drawn with Poisson noise, so every interval is too narrow by
    about sqrt(phi) for VAR = phi*mean. phi is the Pearson dispersion of the
    data around the fitted curve (:func:`estimate_pearson_dispersion`); under
    the Poisson model phi*dof is approximately chi-square with dof degrees of
    freedom, so the fit is flagged when phi > chi2.ppf(level, dof)/dof.

    numCurveParams counts the estimated quantities of the curve (free model
    parameters and free initial values). Returns (flagged, phi, info); info is
    the dict of estimate_pearson_dispersion plus threshold, level and
    widthFactor = sqrt(phi). With warn=True a flagged fit issues one
    ``QuantDiffForecast:overdispersion`` warning. No result is changed.

    A large phi can also come from a curve that does not follow the data (lack
    of fit); either way the Poisson intervals are too narrow. sqrt(phi) is a
    guide to how much, not a correction: phi is estimated from few points.

    On Poisson data the warning appears in about 1% of the fits. With 17
    observations it detects VAR = 6*mean in 99% of the fits but VAR = 2*mean
    in only about 40%, so no warning is not evidence that a Poisson model is
    adequate: compare with a negative binomial fit when in doubt.
    """
    if not (np.isscalar(level) and 0 < level < 1):
        raise QuantDiffForecastError("QuantDiffForecast:overdispersionLevel - the level of the "
                                     "over-dispersion check must be a number between 0 and 1.")
    phi, info = estimate_pearson_dispersion(ydata, fitcurve, numCurveParams, nSeries, fixI0)
    threshold = np.nan
    if info["dof"] >= 1:
        # chi2.ppf(level, dof) = 2*gammaincinv(dof/2, level)
        threshold = float(2.0 * gammaincinv(info["dof"] / 2.0, level) / info["dof"])
    flagged = bool(np.isfinite(phi) and np.isfinite(threshold) and phi > threshold)
    info = dict(info, threshold=threshold, level=float(level),
                widthFactor=float(math.sqrt(phi)) if np.isfinite(phi) and phi > 0 else np.nan)
    if flagged and warn:
        where = "" if window is None else f"Window {window:g}: "
        warnings.warn(
            f"QuantDiffForecast:overdispersion - {where}the counts are about {phi:.1f} "
            f"times more variable than a Poisson model allows (Pearson dispersion {phi:.2f} from "
            f"{info['nUsed']} points; above {threshold:.2f} is unlikely for Poisson data). The "
            "estimates are not affected, but the Poisson bootstrap intervals and prediction "
            f"intervals are too narrow, by a factor of about {info['widthFactor']:.1f} if the "
            f"variance is {phi:.1f} times the mean. Refit with a negative binomial likelihood "
            "(method1 = 3, 4 or 5).", stacklevel=2)
    return flagged, phi, info


def estimate_laplace_scale(ydata, fitcurve, numModelParams, nSeries=1, fixI0=0):
    y = np.asarray(ydata, dtype=float).ravel()
    mu = np.asarray(fitcurve, dtype=float).ravel()
    nT = y.size // nSeries
    use = np.isfinite(y) & np.isfinite(mu)
    fixed = np.zeros(y.size, dtype=bool)
    if fixI0:
        fixed[::nT] = True
    use = use & ~fixed
    dof = use.sum() - numModelParams / 2
    b = np.nan if use.sum() <= numModelParams else float(np.sum(np.abs(y[use] - mu[use])) / dof)
    return b, {"nUsed": int(use.sum()), "dof": dof, "excludedFixed": int(fixed.sum())}


def negative_noise_share(fitcurve, scale, distBoot, nSeries=1, condition_first=True):
    """Expected share of negative bootstrap draws for normal / Laplace noise."""
    info = {"nPoints": 0, "minMean": np.nan, "worstPoint": np.nan}
    if distBoot not in (0, 6) or not np.isscalar(scale) or not np.isfinite(scale) or scale <= 0:
        return np.nan, info
    mu = np.abs(np.asarray(fitcurve, dtype=float).ravel())
    nT = mu.size // nSeries
    noisy = np.ones(mu.size, dtype=bool)
    if condition_first:
        noisy[::nT] = False
    noisy &= np.isfinite(mu)
    if not noisy.any():
        return np.nan, info
    mu = mu[noisy]
    if distBoot == 0:
        p = 0.5 * np.array([math.erfc(m / (scale * math.sqrt(2))) for m in mu])
    else:
        p = 0.5 * np.exp(-mu / scale)
    info = {"nPoints": mu.size, "minMean": float(mu.min()), "worstPoint": float(p.max())}
    return float(p.mean()), info
