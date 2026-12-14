"""Observation noise: AddErrorStructure.m, estimatePearsonDispersion.m,
estimateLaplaceScale.m and quantdiffNegativeNoiseShare.m.

MATLAB's normrnd/poissrnd/nbinrnd/rand used the global random stream; here
every function takes a numpy ``Generator`` explicitly. numpy's
``negative_binomial(n, p)`` has the same (r, p) parameterization as
MATLAB's ``nbinrnd(r, p)`` (failures before the r-th success).
"""
from __future__ import annotations

import math

import numpy as np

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
    eps1 = 0.001
    if dist1 == 0:
        draws = rng.normal(inc, factor1)
    elif dist1 == 1:
        draws = rng.poisson(lam)
    elif dist1 in (2, 3, 4, 5):
        mean1 = np.where(lam == 0, eps1, lam)
        if dist1 == 2:
            var1 = mean1 * factor1
        elif dist1 == 3:
            var1 = mean1 + mean1 * factor1
        elif dist1 == 4:
            var1 = mean1 + factor1 * mean1 ** 2
        else:
            var1 = mean1 + factor1 * mean1 ** d
        # Without over-dispersion (VAR <= mean, up to rounding) the negative binomial
        # has an infinite or negative size: draw its limit, the Poisson, there (v2.2.0,
        # as in AddErrorStructure.m). Every other element is drawn as before.
        over = var1 > mean1 * (1 + 1e-10)
        if np.all(over):
            p1 = mean1 / var1
            r1 = mean1 * p1 / (1 - p1)
            draws = rng.negative_binomial(r1, p1).astype(float)
        else:
            draws = np.empty(lam.shape)
            draws[~over] = rng.poisson(mean1[~over])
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
