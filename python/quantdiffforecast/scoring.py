"""Forecast scores: computeforecastperformance.m, computeWIS.m,
computeQuantiles.m, quantdiffForecastScores.m and computeScoresFromQuantiles.m.

Forecasts use the generalized inverse of the empirical CDF, matching the
weighted linear pool. Parameter and latent-state summaries continue to use
MATLAB's interpolated quantile (Hyndman-Fan type 5).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

WIS_ALPHAS = np.array([0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
ALPHA_QUANTILES = np.array([0.010, 0.025, 0.050, 0.100, 0.150, 0.200, 0.250, 0.300, 0.350,
                            0.400, 0.450, 0.500, 0.550, 0.600, 0.650, 0.700, 0.750, 0.800,
                            0.850, 0.900, 0.950, 0.975, 0.990])
QUANTILE_NAMES = [f"Q_{q:.3f}" for q in ALPHA_QUANTILES]


def mquantile(x, p, axis=None):
    """MATLAB-compatible quantile (Hazen / type 5)."""
    return np.quantile(np.asarray(x, dtype=float), p, axis=axis, method="hazen")


def predictive_quantiles(draws, levels=ALPHA_QUANTILES, *, clamp_nonneg=True):
    """Row-wise empirical inverse CDF. Columns are draws of equal mass.

    Select order statistic ceil(n*p), using the same four-ulp tolerance
    at CDF boundaries as the weighted pool. An incomplete row remains
    unscored, including an unavailable empirical baseline.
    """
    x = np.asarray(draws, dtype=float)
    p = np.atleast_1d(np.asarray(levels, dtype=float))
    if x.ndim != 2 or x.shape[1] == 0:
        raise ValueError("Expected a time-by-draw matrix with at least one draw.")
    if p.ndim != 1 or not np.isfinite(p).all() or np.any((p < 0) | (p > 1)):
        raise ValueError("Forecast probabilities must be between 0 and 1.")
    n = x.shape[1]
    index = np.clip(np.ceil(n * (p - 4 * np.spacing(p))).astype(int) - 1, 0, n - 1)
    out = np.sort(x, axis=1)[:, index]
    out[~np.isfinite(x).all(axis=1)] = np.nan
    return np.maximum(out, 0) if clamp_nonneg else out


def wis_from_quantiles(quantiles, observed, levels=ALPHA_QUANTILES):
    """Per-target WIS from the 23 issued quantiles, using twice the mean quantile loss."""
    q = np.ascontiguousarray(quantiles, dtype=float)
    y = np.asarray(observed, dtype=float).reshape(-1, 1)
    levels = np.asarray(levels, dtype=float).reshape(-1)
    if levels.size != 23 or q.shape != (y.size, levels.size):
        raise ValueError("Expected one row of 23 quantiles per observation.")
    error = y - q
    return 2 * np.mean((levels - (error < 0)) * error, axis=1)


def _forecast_truth(data, n_calib, horizon):
    """Keep one slot per lead. A skipped time would shift later outcomes."""
    data = np.asarray(data, dtype=float)
    if len(data) < n_calib:
        raise ValueError("Missing calibration rows.")
    y = np.full(horizon, np.nan)
    observed = data[n_calib:n_calib + horizon]
    if len(observed):
        t = data[max(0, n_calib - 1):n_calib + len(observed), 0]
        if not np.isfinite(t).all() or not np.allclose(np.diff(t), 1, rtol=0, atol=1e-9):
            raise ValueError("Forecast times must be consecutive unit steps. "
                             "Keep each missing target row and use NaN for its value.")
        y[:len(observed)] = observed[:, 1]
        y[~np.isfinite(y)] = np.nan
    return y


def _interval_hits(y, lower, upper):
    """Return 1, 0 or NaN. An ordinary mean then requires a complete interval history."""
    valid = np.isfinite(y) & np.isfinite(lower) & np.isfinite(upper)
    return np.where(valid, (y >= lower) & (y <= upper), np.nan)


def compute_forecast_performance(data1, datalatest, curves1, curves2, forecastingperiod):
    """computeforecastperformance: returns dict with calibration scalars
    (MAEc, MSEc, RMSEc, PIc, MISc) and per-horizon arrays [h value] for the
    forecast. A running score through h requires observations for leads 1..h."""
    tf2 = data1.shape[0]
    datac = datalatest[:tf2, 1]
    point = predictive_quantiles(curves1, [0.5])[:, 0]
    limits = predictive_quantiles(curves2, [0.025, 0.975])
    ym = point[:tf2]
    out = {}
    out["RMSEC"] = np.sqrt(np.mean((datac - ym) ** 2))
    out["MSEC"] = np.mean((datac - ym) ** 2)
    out["MAEC"] = np.mean(np.abs(datac - ym))
    Lt, Ut = limits[:tf2].T
    out["PIC"] = 100 * np.mean(_interval_hits(datac, Lt, Ut))
    out["MISC"] = np.mean((Ut - Lt) + (2 / 0.05) * (Lt - datac) * (datac < Lt)
                          + (2 / 0.05) * (datac - Ut) * (datac > Ut))
    for k in ("RMSEF", "MSEF", "MAEF", "PIF", "MISF"):
        out[k] = np.zeros((0, 2))
    if forecastingperiod > 0:
        truth = _forecast_truth(datalatest, tf2, forecastingperiod)
        f = slice(tf2, tf2 + forecastingperiod)
        lead = np.arange(1, forecastingperiod + 1)
        error = truth - point[f]
        low, high = limits[f].T
        mis = (high - low) + (2 / 0.05) * ((low - truth) * (truth < low)
                                          + (truth - high) * (truth > high))
        mse = np.cumsum(error ** 2) / lead
        out["RMSEF"] = np.column_stack([lead, np.sqrt(mse)])
        out["MSEF"] = np.column_stack([lead, mse])
        out["MAEF"] = np.column_stack([lead, np.cumsum(np.abs(error)) / lead])
        out["PIF"] = np.column_stack([lead, 100 * np.cumsum(_interval_hits(truth, low, high)) / lead])
        out["MISF"] = np.column_stack([lead, np.cumsum(mis) / lead])
    return out


def compute_wis(data1, datalatest, curves2, forecastingperiod):
    """computeWIS: (mean calibration WIS, array [h, mean WIS over leads 1..h])."""
    tf2 = data1.shape[0]
    datac = datalatest[:tf2, 1]
    qc, qf, _ = compute_quantiles(data1, curves2, forecastingperiod)
    WISC = float(np.mean(wis_from_quantiles(qc, datac)))
    WISFS = np.zeros((0, 2))
    if forecastingperiod > 0:
        wisf = wis_from_quantiles(qf, _forecast_truth(datalatest, tf2, forecastingperiod))
        h = np.arange(1, forecastingperiod + 1)
        WISFS = np.column_stack([h, np.cumsum(wisf) / h])
    return WISC, WISFS


def compute_quantiles(data1, curves2, forecastingperiod):
    """computeQuantiles: 23 quantiles (clipped at 0) for calibration and forecast rows."""
    tf2 = data1.shape[0]
    qc = predictive_quantiles(curves2[:tf2, :])
    qf = np.zeros((forecastingperiod, ALPHA_QUANTILES.size))
    if forecastingperiod > 0:
        qf = predictive_quantiles(curves2[tf2:tf2 + forecastingperiod, :])
    return qc, qf, ALPHA_QUANTILES


# ---------------------------------------------------------------------------
# per-horizon scores (quantdiffForecastScores)
# ---------------------------------------------------------------------------
def _local_score(D, y):
    issued = predictive_quantiles(D)
    wis = wis_from_quantiles(issued, y)
    med = issued[:, 11]
    c50 = _interval_hits(y, issued[:, 6], issued[:, 16])
    c95 = _interval_hits(y, issued[:, 1], issued[:, 21])
    return wis, med, c50, c95


def _aggregate(F, k, nB):
    if k == 1:
        return F
    M = F.shape[1]
    return F.reshape(nB, k, M).sum(axis=1)


def forecast_scores(draws, datalatest, nCalib, horizon, aggregate=1, baseline_draws=None, *, baseline_target_draws=None):
    """quantdiffForecastScores. Returns dict with DataFrames 'perHorizon' and
    'cumulative' and a dict 'summary'. baseline_draws contains whole trajectories.
    baseline_target_draws contains marginal samples for each already aggregated target.
    Coverage in the summary requires all blocks. nScored counts observed,
    scorable blocks and the loss summaries still use those blocks."""
    draws = np.atleast_2d(np.asarray(draws, dtype=float))
    datalatest = np.atleast_2d(np.asarray(datalatest, dtype=float))
    k = int(aggregate)
    if draws.shape[0] < nCalib + horizon:
        raise ValueError(f"quantdiffForecastScores:rows - draws has {draws.shape[0]} rows; "
                         f"{nCalib} calibration rows + {horizon} forecast steps are needed.")
    nB = horizon // k
    if nB < 1:
        raise ValueError(f"quantdiffForecastScores:aggregate - 'Aggregate' = {k} is longer "
                         f"than the horizon ({horizon} steps).")
    D = _aggregate(draws[nCalib:nCalib + nB * k, :], k, nB)
    nObs = datalatest.shape[0]
    truth = _forecast_truth(datalatest, nCalib, nB * k)
    y = truth.reshape(nB, k).sum(axis=1)
    tFrom = np.full(nB, np.nan)
    tTo = np.full(nB, np.nan)
    stepFrom = np.arange(nB) * k + 1
    stepTo = stepFrom + k - 1
    for b in range(nB):
        r0 = nCalib + stepFrom[b] - 1
        r1 = nCalib + stepTo[b] - 1
        if r0 < nObs:
            tFrom[b] = datalatest[r0, 0]
        if r1 < nObs:
            tTo[b] = datalatest[r1, 0]
    wis, med, c50, c95 = _local_score(D, y)
    with np.errstate(invalid="ignore"):
        wisLog, _, _, _ = _local_score(np.log1p(np.maximum(D, 0)), np.log1p(np.maximum(y, 0)))
    absErr = np.abs(y - med)
    sqErr = (y - med) ** 2
    scored = np.isfinite(y) & np.isfinite(med)
    c50[~scored] = np.nan
    c95[~scored] = np.nan
    wisLog[~scored] = np.nan
    per = pd.DataFrame({"horizon": np.arange(1, nB + 1), "step_from": stepFrom, "step_to": stepTo,
                        "time_from": tFrom, "time_to": tTo, "observed": y, "median": med,
                        "abs_error": absErr, "sq_error": sqErr, "cover50": c50, "cover95": c95,
                        "WIS": wis, "WIS_log": wisLog})
    if baseline_target_draws is not None:
        if baseline_draws is not None:
            raise ValueError("Supply either baseline trajectories or baseline target draws.")
        baseline_target_draws = np.asarray(baseline_target_draws, dtype=float)
        if baseline_target_draws.ndim != 2 or baseline_target_draws.shape[0] != nB:
            raise ValueError("baseline_target_draws must have one row per scored target.")
    elif baseline_draws is not None:
        bd = np.asarray(baseline_draws, dtype=float)
        if bd.shape[0] < nCalib + horizon:
            raise ValueError("quantdiffForecastScores:baseline - BaselineDraws too short.")
        baseline_target_draws = _aggregate(bd[nCalib:nCalib + nB * k, :], k, nB)
    if baseline_target_draws is not None:
        wisBase, _, _, _ = _local_score(baseline_target_draws, y)
        per["WIS_baseline"] = wisBase
        per["relWIS"] = wis / np.where(wisBase > 0, wisBase, np.nan)
    h = np.arange(1, nB + 1)
    cum = pd.DataFrame({"horizon": h, "MAE": np.cumsum(absErr) / h, "MSE": np.cumsum(sqErr) / h,
                        "coverage50": 100 * np.cumsum(c50) / h, "coverage95": 100 * np.cumsum(c95) / h,
                        "WIS": np.cumsum(wis) / h, "WIS_log": np.cumsum(wisLog) / h})

    per["WIS_at_lead"] = wis
    per["WIS_through_lead"] = cum["WIS"]
    per["absolute_error_at_lead"] = absErr
    per["MAE_through_lead"] = cum["MAE"]
    per["squared_error_at_lead"] = sqErr
    per["MSE_through_lead"] = cum["MSE"]
    per["coverage95_pct_at_lead"] = 100 * c95
    per["coverage95_pct_through_lead"] = cum["coverage95"]
    if baseline_target_draws is not None:
        per["WIS_baseline_at_lead"] = wisBase
        per["WIS_baseline_through_lead"] = np.cumsum(wisBase) / h

    def m(a):
        return float(np.mean(a[scored])) if scored.any() else np.nan
    summary = {"nScored": int(scored.sum()), "MAE": m(absErr), "MSE": m(sqErr),
               "RMSE": float(np.sqrt(m(sqErr))), "coverage50": 100 * np.mean(c50),
               "coverage95": 100 * np.mean(c95), "WIS": m(wis), "WIS_log": m(wisLog)}
    if baseline_target_draws is not None:
        both = scored & np.isfinite(per["WIS_baseline"].to_numpy())
        wb = float(np.mean(per["WIS_baseline"].to_numpy()[both])) if both.any() else np.nan
        summary["WIS_baseline"] = wb
        summary["relWIS"] = float(np.mean(wis[both]) / wb) if wb > 0 else np.nan
    return {"perHorizon": per, "cumulative": cum, "summary": summary}


def scores_from_quantiles(Q, levels, datalatest, nCalib, horizon):
    """computeScoresFromQuantiles: [MAE MSE coverage95 WIS] for calibration and
    the running means per lead (rows [h MAE MSE coverage WIS])."""
    levels = np.asarray(levels, dtype=float)

    def col(p):
        j = np.where(np.abs(levels - p) < 1e-9)[0]
        if j.size == 0:
            raise ValueError(f"The quantile level {p:g} is required but is not among the supplied levels.")
        return j[0]
    iMed = col(0.5)
    iLo = [col(a / 2) for a in WIS_ALPHAS]
    iHi = [col(1 - a / 2) for a in WIS_ALPHAS]
    iL95, iU95 = col(0.025), col(0.975)
    nRows = nCalib + horizon
    if len(Q) < nRows:
        raise ValueError("One row of quantiles is required for each calibration and forecast step.")
    Qr = np.asarray(Q[:nRows], dtype=float)
    truth = _forecast_truth(datalatest, nCalib, horizon)
    yr = np.r_[np.asarray(datalatest, dtype=float)[:nCalib, 1], truth]
    m = np.maximum(Qr[:, iMed], 0)
    absErr = np.abs(yr - m)
    sqErr = (yr - m) ** 2
    inside = _interval_hits(yr, np.maximum(Qr[:, iL95], 0), np.maximum(Qr[:, iU95], 0))
    issued_columns = iLo + [iMed] + iHi[::-1]
    issued = np.maximum(Qr[:, issued_columns], 0)
    wis = wis_from_quantiles(issued, yr, levels[issued_columns])
    c = slice(0, nCalib)
    perfC = np.array([absErr[c].mean(), sqErr[c].mean(), 100 * inside[c].mean(), wis[c].mean()])
    perfF = None
    if horizon > 0:
        # Use the same accumulation order as forecast_scores and compute_wis.
        h = np.arange(1, horizon + 1)
        f = slice(nCalib, nRows)
        perfF = np.column_stack([h, np.cumsum(absErr[f]) / h, np.cumsum(sqErr[f]) / h,
                                 100 * np.cumsum(inside[f]) / h, np.cumsum(wis[f]) / h])
    return perfC, perfF
