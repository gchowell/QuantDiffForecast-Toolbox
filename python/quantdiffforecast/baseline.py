"""Empirical persistence and optional simulated reference forecasts."""
from __future__ import annotations

import numpy as np


def _randi(rs, n, shape):
    u = rs.random_sample(size=(shape[1], shape[0])).T      # column-major fill, like MATLAB
    return np.minimum(np.ceil(u * n).astype(int), n) - 1   # 0-based


def empirical_targets(y, horizon, window=1, aggregate=1, n_samples=200):
    """Forecast complete target blocks. Discard leading partial calibration blocks."""
    for name, value in (("window", window), ("aggregate", aggregate), ("n_samples", n_samples), ("horizon", horizon)):
        if not np.isscalar(value) or not np.isfinite(value) or value < 1 or int(value) != value:
            raise ValueError(f"{name} must be a positive integer")
    window, aggregate, n_samples, horizon = map(int, (window, aggregate, n_samples, horizon))
    y = np.asarray(y, dtype=float).reshape(-1)
    if y.size == 0 or not np.all(np.isfinite(y)):
        raise ValueError("Baseline calibration values must be nonempty and finite")
    leads = horizon // aggregate
    samples = np.full((leads, n_samples), np.nan)
    if aggregate > 1:
        y = y[y.size % aggregate:].reshape(-1, aggregate).sum(axis=1)
        window = 1  # persistence of the last complete total at the target frequency
    window = min(window, y.size)
    point = np.full(leads, np.nan)
    if window == 0:
        return point, samples, window
    totals = np.r_[0.0, np.cumsum(y)]
    means = (totals[window:] - totals[:-window]) / window
    point.fill(np.mean(y[-window:]))
    probabilities = (np.arange(n_samples) + 0.5) / n_samples
    offsets = None
    for h in range(1, leads + 1):
        count = len(means) - h
        if count >= 5:
            errors = y[window + h - 1:] - means[:count]
            ordered = np.sort(np.r_[errors, -errors])
            # Hazen interpolation, using the same arithmetic as the other toolboxes.
            position = np.clip(probabilities * ordered.size + 0.5, 1, ordered.size)
            lower = np.floor(position).astype(int)
            upper = np.minimum(lower + 1, ordered.size)
            weight = position - lower
            offsets = ordered[lower - 1] * (1 - weight) + ordered[upper - 1] * weight
        if offsets is not None:
            samples[h - 1] = np.maximum(0, point[h - 1] + offsets)
    return point, samples, window


def baseline_forecast(data1, horizon, type="flat", Ndraws=None, seed=1, k=None, *, window=1):
    """Return ((n + horizon) x Ndraws) draws and an info dict.

    'flat'  : trailing mean plus symmetric historical errors at each lead (200 points by default)
    'flat_legacy' : last value plus sums of resampled, symmetrised past changes
    'trend' : log-linear fit to the last k (default min(7, n)) points,
              extrapolated, with resampled detrended log increments
    Rows 0..n-1 repeat the calibration data; draws are clipped at 0.
    """
    y = np.asarray(data1, dtype=float)[:, 1].ravel()
    n = y.size
    if type.lower() == "flat":
        point, samples, used = empirical_targets(y, horizon, window, n_samples=200 if Ndraws is None else Ndraws)
        return np.vstack((np.broadcast_to(y[:, None], (n, samples.shape[1])), samples)), {
            "type": "flat", "lastValue": y[-1], "nDiffs": n - 1, "k": None, "slope": np.nan,
            "Ndraws": samples.shape[1], "seed": seed, "point": point, "window": used}
    if Ndraws is None:
        Ndraws = 6000
    if n < 3:
        raise ValueError(f"baselineForecast:data - At least 3 calibration points are needed (got {n}).")
    if horizon < 1 or int(horizon) != horizon:
        raise ValueError("baselineForecast:horizon - horizon must be a positive integer.")
    if not np.all(np.isfinite(y)):
        raise ValueError("baselineForecast:data - Calibration data must be finite.")
    Ndraws = 2 * int(np.ceil(Ndraws / 2))
    half = Ndraws // 2
    rs = np.random.RandomState(seed)
    info = {"type": type, "lastValue": y[-1], "nDiffs": n - 1, "k": None, "slope": np.nan,
            "Ndraws": Ndraws, "seed": seed}
    t = type.lower()
    if t == "flat_legacy":
        dd = np.diff(y)
        sym = np.concatenate([dd, -dd])
        idx = _randi(rs, sym.size, (horizon, half))
        paths = np.cumsum(sym[idx], axis=0)
        fore = y[-1] + np.hstack([paths, -paths])
    elif t == "trend":
        if k is None:
            k = min(7, n)
        k = max(3, min(k, n))
        info["k"] = k
        tt = np.arange(1, n + 1, dtype=float)
        tk = tt[-k:]
        lk = np.log(y[-k:] + 1)
        X = np.column_stack([np.ones(k), tk])
        coef = np.linalg.lstsq(X, lk, rcond=None)[0]
        b = coef[1]
        info["slope"] = b
        mlog = coef[0] + b * (n + np.arange(1, horizon + 1))
        dl = np.diff(np.log(y + 1)) - b
        sym = np.concatenate([dl, -dl])
        idx = _randi(rs, sym.size, (horizon, half))
        paths = np.cumsum(sym[idx], axis=0)
        fore = np.exp(mlog[:, None] + np.hstack([paths, -paths])) - 1
    else:
        raise ValueError(f"baselineForecast:type - type must be 'flat', 'flat_legacy' or 'trend' (got '{type}').")
    fore = np.maximum(fore, 0)
    draws = np.vstack([np.tile(y[:, None], (1, Ndraws)), fore])
    return draws, info
