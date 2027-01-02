"""Model comparison and forecast ensembles.

Python port of quantdiffCompareForecasts.m, ensembleWeights.m,
getensemble_linearpool_from_curves.m and run_ensemble.m.

Like the MATLAB functions, these read the saved forecast files
(Forecast-ODEModel-*.npz here) of each model, so models are compared on
exactly the predictive draws that were scored when they were run.
"""
from __future__ import annotations

import os
import re
from numbers import Integral, Real

import numpy as np
import pandas as pd

from .weight_rules import ensemble_weight_rule, relative_wis_weights, write_ensemble_weights

from .baseline import baseline_forecast, empirical_targets
from .config import (Options, QuantDiffForecastError, check_negative_data, load_data,
                     series_metadata, series_tag, validate_mapping)
from .provenance import check_forecast_config, forecast_config
from .runners import forecast_member_name, forecast_table, load_forecast, run_forecasting
from .scoring import (ALPHA_QUANTILES, QUANTILE_NAMES, _forecast_truth, compute_quantiles,
                      forecast_scores, predictive_quantiles,
                      scores_from_quantiles, wis_from_quantiles)

LEVELS_Q = ALPHA_QUANTILES


def _baseline_count(value):
    """Simulated baselines use antithetic pairs, independent of all members."""
    if (isinstance(value, (bool, np.bool_)) or not isinstance(value, Real)
            or not np.isfinite(value) or value < 1 or int(value) != value):
        raise ValueError("baseline_draws must be a positive integer.")
    return 2 * ((int(value) + 1) // 2)


def _series_suffix(options_list, position):
    """Check every member before loading or generating any forecasts."""
    if not len(options_list):
        raise QuantDiffForecastError("At least one forecast member is required.")
    if (isinstance(position, (bool, np.bool_)) or not isinstance(position, Integral)
            or position < 0):
        raise QuantDiffForecastError("fit_index must be a 0-based integer series position.")
    for k, o in enumerate(options_list):
        validate_mapping(o.vars)
        if position >= len(o.vars.fit_index):
            raise QuantDiffForecastError(f"fit_index {position} is out of range for member {k + 1}.")
    # The selected observation can correspond to a different state in each model.
    if any(len(o.vars.fit_index) > 1 for o in options_list):
        return "-" + series_tag(options_list[0].vars, int(position), include_position=True)
    return ""


def _member_paths(options_list, expected, fit_pos, tstart, tend, W, horizon):
    paths = [os.path.join(o.outdir(), forecast_member_name(o, fit_pos, tstart, tend, W, horizon))
             for o in options_list]
    seen = {}
    for path, config in zip(paths, expected):
        key = os.path.normcase(os.path.realpath(path))
        if key in seen and seen[key] != config:
            raise ValueError(f"Different configurations share forecast file {path}. "
                             "Give each configuration a distinct model.name before running.")
        seen[key] = config
    return paths


def _load_member(path, expected, opts, position, tstart, horizon):
    result = load_forecast(path)
    meta = result.get("meta", {})
    check_forecast_config(meta.get("forecast_config"), expected, path)
    # All slices share a configuration digest, so also verify the saved slice.
    if any(meta.get(key) != value for key, value in series_metadata(opts.vars, position).items()):
        raise QuantDiffForecastError(f"Saved forecast {path} does not match the requested series. "
                                     "Regenerate the forecast with the current runner.")
    # Saved files can predate count checks. Validate raw observations before aggregation.
    check_negative_data(opts.method1, result["datalatest"], range(1, len(result["data1"]) + 1),
                        "saved forecast", fix_initial=opts.params.fixI0,
                        horizon=horizon, row_offset=tstart - 1)
    return result


def compare_forecasts(options_list, windows, horizon, labels=None, tend=None, run=False, seed=1,
                      aggregate=1, baseline="flat", fit_index=0, save=True, name="comparison",
                      n_jobs=1, verbose=True, *, baseline_draws=6000):
    """quantdiffCompareForecasts.

    options_list  list of Options objects (one per model)
    windows       rows [first calibration row (1-based), number of calibration rows]
    fit_index     position within vars.fit_index of the series to score (0-based)
    baseline_draws  simulated trend or flat_legacy draws (rounded up to even).
                    The empirical flat baseline retains its 200 deterministic samples.
    Returns a dict with DataFrames perHorizon, byHorizon and summary.
    nTargets and nWindows count scores common to all models. WIS_paired and
    WIS_baseline use only the subset with an available baseline score.
    relWIS is the ratio of those paired means when WIS_baseline is positive.
    """
    baseline_draws = _baseline_count(baseline_draws)
    if isinstance(options_list, Options):
        options_list = [options_list]
    suffix = _series_suffix(options_list, fit_index)
    fit_index = int(fit_index)
    K = len(options_list)
    windows = np.atleast_2d(np.asarray(windows))
    if windows.shape[1] != 2 or np.any(windows < 1) or np.any(windows != np.floor(windows)):
        raise ValueError("quantdiffCompareForecasts:windows - windows must have one row per "
                         "forecast origin: [tstart windowsize], positive integers.")
    windows = windows.astype(int)
    nW = windows.shape[0]
    labels = list(labels) if labels else [o.name or o.model.name for o in options_list]
    if len(labels) != K:
        raise ValueError("'labels' must have one entry per options object.")
    if tend is None:
        tends = windows[:, 0]
    else:
        tends = np.full(nW, tend) if np.isscalar(tend) else np.asarray(tend)
    baseline = baseline.lower()
    if baseline not in ("flat", "flat_legacy", "trend", "none"):
        raise ValueError("'baseline' must be 'flat', 'flat_legacy', 'trend' or 'none'.")
    if baseline == "flat" and aggregate == 1 and any(o.baseline_window != options_list[0].baseline_window for o in options_list):
        raise ValueError("Models scored together must share the baseline window.")
    nH = horizon // aggregate
    if nH < 1:
        raise ValueError(f"'aggregate' = {aggregate} is longer than the horizon ({horizon} steps).")

    shape = (nW, nH, K)
    AE, SE, C50, C95, WIS, WISL, MED = (np.full(shape, np.nan) for _ in range(7))
    OBS = np.full((nW, nH), np.nan)
    WISB = np.full((nW, nH), np.nan)
    used_windows = np.zeros(nW, dtype=int)
    ORIGIN = np.full(nW, np.nan)
    files = [[None] * K for _ in range(nW)]
    statuses = [[None] * K for _ in range(nW)]
    expected = [forecast_config(o, load_data(o)) for o in options_list]
    for w in range(nW):
        tstart, W = int(windows[w, 0]), int(windows[w, 1])
        obsRef, baseDraws, target_draws = None, None, None
        paths = _member_paths(options_list, expected, fit_index, tstart, int(tends[w]), W, horizon)
        for k, (o, fpath) in enumerate(zip(options_list, paths)):
            if not os.path.isfile(fpath) and run and tends[w] == tstart:
                if verbose:
                    print(f"compare_forecasts: running {labels[k]} for rows {tstart}-"
                          f"{tstart + W - 1}, horizon {horizon} ...")
                run_forecasting(o, tstart, tstart, W, horizon, seed=seed, n_jobs=n_jobs,
                                verbose=False, plot=False)
            if not os.path.isfile(fpath):
                raise FileNotFoundError(
                    f"quantdiffCompareForecasts:missing - No result file for {labels[k]}, "
                    f"calibration rows {tstart}-{tstart + W - 1}, horizon {horizon}:\n  {fpath}\n"
                    "Run run_forecasting first, or call this function with run=True.")
            F = _load_member(fpath, expected[k], o, fit_index, tstart, horizon)
            files[w][k] = os.path.basename(fpath)
            statuses[w][k] = F["meta"]["bootstrapStatus"]
            nCalib = F["data1"].shape[0]
            obs = F["datalatest"][:, [0, fit_index + 1]]
            calib = F["data1"][:, [0, fit_index + 1]]
            nCmp = min(obs.shape[0], nCalib + horizon)
            if k == 0:
                obsRef = obs[:nCmp]
                calib_ref = calib
                ORIGIN[w] = obs[nCalib - 1, 0]
                if baseline == "flat":
                    _, target_draws, used_windows[w] = empirical_targets(calib[:, 1], horizon, o.baseline_window, aggregate)
                elif baseline != "none":
                    baseDraws, _ = baseline_forecast(calib, horizon, baseline, baseline_draws, seed)
            elif (nCalib != W or not np.array_equal(calib, calib_ref, equal_nan=True)
                  or not np.array_equal(obs[:nCmp], obsRef, equal_nan=True)):
                raise ValueError(f"quantdiffCompareForecasts:data - {labels[k]} was fitted to "
                                 f"different data than {labels[0]}.")
            S = forecast_scores(F["forecast2"], obs, nCalib, horizon, aggregate=aggregate,
                                baseline_draws=baseDraws, baseline_target_draws=target_draws)
            T = S["perHorizon"]
            if k == 0 and baseline != "none":
                WISB[w] = T["WIS_baseline"]
            OBS[w] = T["observed"]
            MED[w, :, k], AE[w, :, k], SE[w, :, k] = T["median"], T["abs_error"], T["sq_error"]
            C50[w, :, k], C95[w, :, k] = T["cover50"], T["cover95"]
            WIS[w, :, k], WISL[w, :, k] = T["WIS"], T["WIS_log"]

    rows = []
    for k in range(K):
        for w in range(nW):
            for h in range(nH):
                rows.append([labels[k], windows[w, 0], windows[w, 1], ORIGIN[w], h + 1, OBS[w, h],
                             MED[w, h, k], AE[w, h, k], SE[w, h, k], C50[w, h, k], C95[w, h, k],
                             WIS[w, h, k], WISL[w, h, k], WISB[w, h]])
    per = pd.DataFrame(rows, columns=["model", "tstart", "windowsize", "origin_time", "horizon",
                                      "observed", "median", "abs_error", "sq_error", "cover50",
                                      "cover95", "WIS", "WIS_log", "WIS_baseline"])
    if baseline == "flat":
        per["baseline_window"] = np.tile(np.repeat(used_windows, nH), K)
    per["relWIS"] = per["WIS"] / per["WIS_baseline"].where(per["WIS_baseline"] > 0)

    baseline_count = {"flat": 200, "none": 0}.get(baseline, baseline_draws)
    per["baseline_draws"] = baseline_count
    # Each contiguous block contains one model and one forecast origin.
    h = np.arange(1, nH + 1)
    for field in ("WIS", "WIS_baseline"):
        values = per[field].to_numpy().reshape(-1, nH)
        per[field + "_at_lead"] = per[field]
        per[field + "_through_lead"] = (np.cumsum(values, axis=1) / h).ravel()

    # Keep absolute scores even when a short history cannot supply a baseline.
    # WISB stays missing when the baseline is disabled.
    common = np.all(np.isfinite(WIS), axis=2)

    def means(ae, se, c50, c95, wis, wisl, wisb, use):
        n = int(use.sum())
        if n == 0:
            return [np.nan] * 8 + [0, np.nan, 0]
        paired = use & np.isfinite(wisb)
        nb = int(paired.sum())
        wp = wis[paired].mean() if nb else np.nan
        wb = wisb[paired].mean() if nb else np.nan
        return [ae[use].mean(), np.sqrt(se[use].mean()), 100 * c50[use].mean(),
                100 * c95[use].mean(), wis[use].mean(), wisl[use].mean(),
                wb, wp / wb if wb > 0 else np.nan, n, wp, nb]
    cols = ["MAE", "RMSE", "coverage50", "coverage95", "WIS", "WIS_log", "WIS_baseline", "relWIS"]
    by = [[labels[k], h + 1] + means(AE[:, h, k], SE[:, h, k], C50[:, h, k], C95[:, h, k],
                                      WIS[:, h, k], WISL[:, h, k], WISB[:, h], common[:, h])
          for k in range(K) for h in range(nH)]
    byH = pd.DataFrame(by, columns=["model", "horizon"] + cols +
                       ["nWindows", "WIS_paired", "nWindowsBaseline"])
    byH["nWindowsModel"] = byH["nWindows"]
    sm = [[labels[k]] + means(AE[:, :, k], SE[:, :, k], C50[:, :, k], C95[:, :, k], WIS[:, :, k],
                              WISL[:, :, k], WISB, common) for k in range(K)]
    summary = pd.DataFrame(sm, columns=["model"] + cols + ["nTargets", "WIS_paired", "nTargetsBaseline"])
    summary["nTargetsModel"] = summary["nTargets"]
    # Full-horizon coverage requires all observations even when some losses
    # can be compared on a smaller set of shared targets.
    if not np.isfinite(OBS).all():
        summary[["coverage50", "coverage95"]] = np.nan
    R = {"perHorizon": per, "byHorizon": byH, "summary": summary, "windows": windows,
         "horizon": horizon, "aggregate": aggregate, "baseline": baseline, "files": files,
         "bootstrapStatus": statuses, "baseline_draws": baseline_count,
         "series": series_metadata(options_list[0].vars, fit_index)}
    if save:
        outdir = options_list[0].outdir()
        stem = os.path.join(outdir, "scores-comparison-" + re.sub(r'[\s/\\:*?"<>|]+', "_", name))
        R["savedFiles"] = {}
        for key in ("perHorizon", "byHorizon", "summary"):
            path = f"{stem}-{key.lower()}{suffix}.csv"
            R[key].to_csv(path, index=False)
            R["savedFiles"][key] = path
        R["savedTo"] = stem
    if verbose:
        print(f"\nForecast comparison: {nW} window(s), horizon {horizon}, baseline: {baseline}. "
              f"{summary.nTargetsModel.iloc[0]} common model target(s), "
              f"{summary.nTargetsBaseline.iloc[0]} paired with the baseline.")
        print(summary.to_string(index=False))
    return R


# ---------------------------------------------------------------------------
# ensembles
# ---------------------------------------------------------------------------
def ensemble_weights(weight_type1, AICcs=None, WISCs=None):
    """-1 equal, 0/1 Akaike, 2 inverse calibration WIS, 3 softmax calibration WIS.

    Raw scores must already be comparable. Use run_ensemble for saved-fit checks.
    """
    weight_type1, canonical_rule = ensemble_weight_rule(weight_type1)
    A = np.asarray([] if AICcs is None else AICcs, float).ravel()
    scores = np.asarray([] if WISCs is None else WISCs)
    if weight_type1 in (2, 3) and (not np.issubdtype(scores.dtype, np.number) or np.iscomplexobj(scores)
                                     or scores.ndim > 2 or (scores.ndim == 2 and 1 not in scores.shape)):
        raise ValueError("ensembleWeights:WIS - Expected a real vector of calibration WIS values.")
    Wc = scores.ravel()
    if weight_type1 == -1:
        K = max(A.size, Wc.size)
        if K == 0:
            raise ValueError("ensembleWeights:K - Give AICcs or WISCs so the number of models is known.")
        vals, rule = np.ones(K), "equal"
    elif weight_type1 in (0, 1):
        if A.size == 0 or np.any(~np.isfinite(A)):
            raise ValueError("ensembleWeights:AICc - Akaike weights need finite AICc values.")
        vals, rule = np.exp(-(A - A.min()) / 2), "Akaike"
    elif weight_type1 in (2, 3):
        if (Wc.size == 0 or (A.size and A.size != Wc.size) or np.any(~np.isfinite(Wc) | (Wc <= 0))):
            raise ValueError("ensembleWeights:WIS - Each selected member needs a finite, positive calibration WIS.")
        vals = relative_wis_weights(Wc.astype(float), weight_type1)
        rule = "inverse WIS" if weight_type1 == 2 else "softmax WIS"
    else:
        raise ValueError(f"ensembleWeights:type - weight_type1 must be -1, 0, 1, 2 or 3 (got {weight_type1}).")
    return vals / vals.sum(), {"rule": rule, "raw": vals, "weight_type1": weight_type1, "weight_rule": canonical_rule}


def _weighted_quantiles(values, weights, probs):
    """Exact weighted empirical quantile inf{x : F(x) >= p}; values T x n."""
    if np.all(weights == weights[0]):
        return predictive_quantiles(values, probs, clamp_nonneg=False)
    order = np.argsort(values, axis=1, kind="stable")
    sv = np.take_along_axis(values, order, axis=1)
    # Pairwise prefix sums keep long runs of small draw weights from moving a CDF boundary.
    cw = weights[order].copy()
    stride = 1
    while stride < cw.shape[1]:
        cw[:, stride:] = cw[:, stride:] + cw[:, :-stride]
        stride *= 2
    cw /= cw[:, -1:]
    out = np.empty((values.shape[0], len(probs)))
    for j, p in enumerate(probs):
        if p <= 0:
            idx = np.zeros(values.shape[0], int)
        elif p >= 1:
            idx = np.full(values.shape[0], values.shape[1] - 1)
        else:
            idx = np.argmax(cw >= p - 4*np.spacing(float(p)), axis=1)
        out[:, j] = sv[np.arange(values.shape[0]), idx]
    out[~np.isfinite(values).all(axis=1)] = np.nan
    return out


def _pooled_model_median(members, weights, n_rows):
    """Inverse-CDF median of noise-free draws, preserving each member's mass."""
    active = [(member, weight) for member, weight in zip(members, weights) if weight > 0]
    if any("forecast1" not in member or not np.size(member["forecast1"]) for member, _ in active):
        return np.full(n_rows, np.nan)
    curves = [member["forecast1"] for member, _ in active]
    mass = np.concatenate([np.full(c.shape[1], w / c.shape[1]) for c, (_, w) in zip(curves, active)])
    return _weighted_quantiles(np.hstack(curves), mass, [0.5])[:, 0]


def linear_pool(weights, curves, probs_out=(0.5, 0.025, 0.975), clamp_nonneg=True, Nens=None, seed=1):
    """getensemble_linearpool_from_curves: weighted linear pool of the members'
    predictive draws.

    Returns (Qens, forecast1, curvesEns): quantiles at probs_out, the
    [median, 2.5%, 97.5%] summary, and Nens whole trajectories sampled from
    the members in proportion to the weights.
    """
    w = np.asarray(weights, float).ravel()
    K = len(curves)
    if w.size != K:
        raise ValueError("weights length must equal the number of model matrices.")
    if np.any(~np.isfinite(w) | (w < 0)) or abs(w.sum() - 1) > 1e-8:
        raise ValueError("weights must sum to one (tolerance 1e-8).")
    mats = [np.maximum(np.asarray(c, float), 0) if clamp_nonneg else np.asarray(c, float) for c in curves]
    T = mats[0].shape[0]
    if any(m.ndim != 2 or m.shape[0] != T or m.shape[1] == 0 for m in mats):
        raise ValueError("Model matrices must share a time grid and each contain at least one draw.")
    counts = [m.shape[1] for m in mats]
    active = np.where(w > 0)[0]
    pooled = np.hstack([mats[i] for i in active])
    pw = np.concatenate([np.full(counts[i], w[i] / counts[i]) for i in active])
    probs_out = np.asarray(probs_out, float)
    # Resolve all displayed and scored probabilities from a single sorted pool.
    levels, positions = np.unique(np.r_[probs_out, 0.5, 0.025, 0.975], return_inverse=True)
    quantiles = _weighted_quantiles(pooled, pw, levels)
    Qens = quantiles[:, positions[:-3]]
    forecast1 = quantiles[:, positions[-3:]]
    Nens = min(counts) if Nens is None else int(Nens)
    curvesEns = None
    if Nens > 0:
        rs = np.random.RandomState(int(seed))
        aw = w[active] / w[active].sum()
        cum = np.cumsum(aw)
        cum[-1] = 1.0
        u = rs.random_sample(Nens)
        lab = np.searchsorted(cum, u, side="left") if active.size > 1 else np.zeros(Nens, int)
        curvesEns = np.zeros((T, Nens))
        for a, i in enumerate(active):
            loc = np.where(lab == a)[0]
            if loc.size:
                chosen = np.minimum(np.ceil(rs.random_sample(loc.size) * counts[i]).astype(int), counts[i]) - 1
                curvesEns[:, loc] = mats[i][:, chosen]
    return Qens, forecast1, curvesEns


def _check_aicc_inputs(options, inputs, names, start, length):
    """The joint likelihood uses all responses, regardless of the plotted series."""
    # Every requested window begins at start. Check their union before writing any pool.
    rows = slice(start - 1, start - 1 + length)
    ref = inputs[0][rows]
    count_methods = (1, 3, 4, 5)  # method 0 uses a Gaussian density even with count bootstrap noise
    for k, (opt, data) in enumerate(zip(options, inputs)):
        if length < 1 or len(data[rows]) != length:
            reason = "the requested calibration rows are unavailable"
        elif opt.params.fixI0 != options[0].params.fixI0:
            reason = "fixI0 differs, so the fits score different initial observations"
        elif (opt.method1 in count_methods) != (options[0].method1 in count_methods):
            reason = "a count probability mass and a continuous density use different scales"
        elif data.shape[1] != ref.shape[1]:
            reason = "the fits use different numbers of response series"
        elif not np.array_equal(data[rows], ref, equal_nan=True):
            reason = "calibration times or response values differ across the full set of fitted series"
        else:
            continue
        raise QuantDiffForecastError(
            f"Incompatible AICc for model {k + 1} ({names[k]}) relative to model 1 "
            f"(start {start}, window {length}): {reason}. "
            "Refit on comparable data or select 'equal' for a common forecast target.")


def run_ensemble(options_list, model_names, weight_type1, calibrationperiods, forecastingperiod,
                 name_ensemble, tstart=1, tend=1, Nens=None, seed=1, plot=True, fit_index=0,
                 verbose=True, *, baseline_draws=6000):
    """run_ensemble: pool the saved forecasts of several models.

    Each member must already have been run (run_forecasting) for the same
    window and horizon. fit_index selects the 0-based position of the observed
    series in every member. Returns a dict with weights, member and ensemble scores
    and the relative WIS against the flat and trend baselines. Nens is retained
    for compatibility. The Python plot uses exact quantile bands and requires
    no sampled paths. baseline_draws controls the trend reference sample
    (rounded up to even), independently of the member and pool sizes.
    Akaike weights require the same calibration times, all observed response
    columns in the same order, the same fixI0 and a common likelihood scale.
    """
    baseline_draws = _baseline_count(baseline_draws)
    weight_type1, canonical_rule = ensemble_weight_rule(weight_type1)
    suffix = _series_suffix(options_list, fit_index)
    fit_index = int(fit_index)
    K = len(options_list)
    if len(model_names) != K:
        raise ValueError("model_names must have one entry per options object.")
    if any(o.baseline_window != options_list[0].baseline_window for o in options_list):
        raise ValueError("Ensemble members must share the baseline window.")
    cps = np.atleast_1d(calibrationperiods).astype(int)
    nW = cps.size
    outdir = options_list[0].outdir()
    R = {"calibrationperiods": cps, "members": list(model_names), "weight_type1": weight_type1,
         "series": series_metadata(options_list[0].vars, fit_index),
         "rule": "", "weight_rule": canonical_rule, "weights": np.full((nW, K), np.nan), "AICcs": np.full((nW, K), np.nan),
         "performanceC_models": np.full((nW, 4, K), np.nan),
         "performanceF_models": np.full((nW, 4, K), np.nan),
         "performanceC_ens": np.full((nW, 4), np.nan), "performanceF_ens": np.full((nW, 4), np.nan),
         "performanceF_ens_byhorizon": [None] * nW, "WIS_baselines": np.full((nW, 2), np.nan),
         "relWIS_ens": np.full((nW, 2), np.nan), "relWIS_models": np.full((nW, K, 2), np.nan),
         "bootstrapStatus": [[None] * K for _ in range(nW)],
         "forecast": [None] * nW, "baseline_draws": baseline_draws}
    inputs = [load_data(o) for o in options_list]
    expected = [forecast_config(o, data) for o, data in zip(options_list, inputs)]
    if canonical_rule == "akaike" and nW:
        if (isinstance(tstart, (bool, np.bool_)) or not isinstance(tstart, Real)
                or not float(tstart).is_integer() or tstart < 1):
            raise QuantDiffForecastError("tstart must be a positive integer row number.")
        tstart = int(tstart)
        _check_aicc_inputs(options_list, inputs, model_names, tstart, int(cps.max()))
    for wi, W in enumerate(cps):
        S, curves, AICc, WISC = [], [], np.full(K, np.nan), np.full(K, np.nan)
        paths = _member_paths(options_list, expected, fit_index, tstart, tend, int(W), forecastingperiod)
        for k, fpath in enumerate(paths):
            if not os.path.isfile(fpath):
                raise FileNotFoundError(f"run_ensemble:missing - Result file for model {k + 1} "
                                        f"({model_names[k]}), window {W} not found:\n  {fpath}\n"
                                        "Run run_forecasting for it first.")
            F = _load_member(fpath, expected[k], options_list[k], fit_index, tstart, forecastingperiod)
            if canonical_rule == "akaike":
                # Window sizes and origins share a configuration digest. Verify the saved slice.
                observed = inputs[k][tstart - 1:tstart - 1 + W]
                saved = F.get("AICcs")
                if (saved is None or saved.ndim != 2 or not len(saved) or saved.shape[1] < 2
                        or saved[-1, 0] != tstart
                        or not np.array_equal(F["data1"], observed, equal_nan=True)):
                    raise QuantDiffForecastError(
                        f"Incompatible AICc for model {k + 1} ({model_names[k]}): saved calibration "
                        f"data or origin differ from start {tstart}, window {W}. Regenerate this forecast.")
            R["bootstrapStatus"][wi][k] = F["meta"]["bootstrapStatus"]
            S.append(F)
            curves.append(np.maximum(F["forecast2"], 0))
            AICc[k] = F["AICcs"][-1, 1]
        R["AICcs"][wi] = AICc
        if len({c.shape[0] for c in curves}) != 1:
            raise ValueError("run_ensemble:grid - Members have different forecast lengths.")
        data1 = S[0]["data1"][:, [0, fit_index + 1]]
        datalatest = S[0]["datalatest"][:, [0, fit_index + 1]]
        for k in range(1, K):
            if (not np.array_equal(S[k]["data1"][:, [0, fit_index + 1]], data1, equal_nan=True)
                    or not np.array_equal(S[k]["datalatest"][:, [0, fit_index + 1]], datalatest, equal_nan=True)):
                raise ValueError(f"run_ensemble:data - Model {k + 1} ({model_names[k]}) was fitted "
                                 "to different data than model 1.")
        # Saved WISCSS may predate the empirical quantile rule. Score the
        # original draws before calculating either calibration-WIS weight.
        nCalib = data1.shape[0]
        for k in range(K):
            qc, qf, _ = compute_quantiles(data1, S[k]["forecast2"], forecastingperiod)
            Qk = np.vstack([qc, qf])
            pc, pf = scores_from_quantiles(Qk, LEVELS_Q, datalatest, nCalib, forecastingperiod)
            WISC[k] = pc[3]
            R["performanceC_models"][wi, :, k] = pc
            if pf is not None:
                R["performanceF_models"][wi, :, k] = pf[-1, 1:5]
        weights1, winfo = ensemble_weights(weight_type1, AICc, WISC)
        R["weights"][wi] = weights1
        R["rule"] = winfo["rule"]
        Qens, forecast1, _ = linear_pool(weights1, curves, LEVELS_Q, Nens=0, seed=seed)
        perfC_e, perfF_e = scores_from_quantiles(Qens, LEVELS_Q, datalatest, nCalib, forecastingperiod)
        R["performanceC_ens"][wi] = perfC_e
        hasF = perfF_e is not None and datalatest.shape[0] > nCalib
        if hasF:
            R["performanceF_ens"][wi] = perfF_e[-1, 1:5]
        o0 = options_list[0]
        sfx = (f"-model_name-{name_ensemble}-weight_type1-{weight_type1}-method-{o0.method1}-dist-"
               f"{o0.effective_dist1()}-tstart-{tstart}-tend-{tend}-calibrationperiod-{W}-horizon-"
               f"{forecastingperiod}-{o0.caddisease}-{o0.datatype}{suffix}.csv")
        nF = nCalib + forecastingperiod
        ftab = forecast_table(S[0]["timevect2"], S[0]["data_all"][:, fit_index],
                              forecast1[:, 0], forecast1[:, 1], forecast1[:, 2])
        ftab["model_median"] = _pooled_model_median(S, weights1, nF)
        ftab["predictive_median"] = forecast1[:, 0]
        ftab["point_forecast"] = ftab["predictive_median"]
        ftab["point_score_uses_model_median"] = 0
        ftab.to_csv(os.path.join(outdir, "Forecast" + sfx), index=False)
        pd.DataFrame(Qens, columns=QUANTILE_NAMES).to_csv(os.path.join(outdir, "quantile" + sfx), index=False)
        R["forecast"][wi] = ftab
        write_ensemble_weights(os.path.join(outdir, "ensemble-weights" + sfx), model_names, weight_type1, weights1, AICc, WISC)
        ctab = pd.DataFrame([[W, *perfC_e, *weights1]],
                            columns=["Calibrationperiod", "MAE", "MSE", "Coverage 95%PI", "WIS"]
                            + [f"w_{re.sub(r'[^0-9a-zA-Z_]', '_', n)}" for n in model_names])
        ctab.to_csv(os.path.join(outdir, "performance-calibration" + sfx), index=False)
        if hasF:
            calib = data1
            WISb = {}
            for bt in ("flat", "trend"):
                if bt == "flat":
                    bd, info = baseline_forecast(calib, forecastingperiod, window=options_list[0].baseline_window)
                else:
                    bd, _ = baseline_forecast(calib, forecastingperiod, bt, baseline_draws, seed)
                WISb[bt] = forecast_scores(bd, datalatest, nCalib, forecastingperiod)["cumulative"]["WIS"].to_numpy()
            R["WIS_baselines"][wi] = [WISb["flat"][-1], WISb["trend"][-1]]
            denominators = np.column_stack((WISb["flat"], WISb["trend"]))
            denominators[denominators <= 0] = np.nan
            R["relWIS_ens"][wi] = perfF_e[-1, 4] / denominators[-1]
            for k in range(K):
                R["relWIS_models"][wi, k] = R["performanceF_models"][wi, 3, k] / denominators[-1]
            perfF = np.column_stack([perfF_e, WISb["flat"], WISb["trend"],
                                     perfF_e[:, 4, None] / denominators])
            ptab = pd.DataFrame(perfF, columns=["Horizon", "MAE", "MSE", "Coverage 95%PI", "WIS",
                                                "WIS_baseline_flat", "WIS_baseline_trend",
                                                "relWIS_flat", "relWIS_trend"])
            ptab["baseline_window"] = info["window"]
            ptab["trend_baseline_draws"] = baseline_draws
            rows = slice(nCalib, nCalib + forecastingperiod)
            truth = _forecast_truth(datalatest, nCalib, forecastingperiod)
            ptab["WIS_at_lead"] = wis_from_quantiles(Qens[rows], truth, LEVELS_Q)
            ptab["WIS_through_lead"] = perfF_e[:, 4]
            ptab.to_csv(os.path.join(outdir, "performance-forecasting" + sfx), index=False)
            R["performanceF_ens_byhorizon"][wi] = ptab
        if plot:
            from .plotting import plot_ensemble
            plot_ensemble(curves, list(model_names), weights1, forecast1,
                          f"{name_ensemble} ({winfo['rule']})", S[0]["timevect1"], S[0]["timevect2"],
                          datalatest, forecastingperiod,
                          path=os.path.join(outdir, f"fig-ensemble-{re.sub(r'[^0-9a-zA-Z_-]', '_', name_ensemble)}"
                                                    f"-calibrationperiod-{W}{suffix}.png"))
        if verbose:
            print(f"Window {W}: weights {np.round(weights1, 3)} ({winfo['rule']}); ensemble "
                  f"calibration WIS {perfC_e[3]:.3g} vs members {np.round(WISC, 3)}")
            if hasF:
                print(f"           horizon {forecastingperiod} relative WIS vs flat / trend baseline: "
                      f"ensemble {R['relWIS_ens'][wi, 0]:.2f} / {R['relWIS_ens'][wi, 1]:.2f}")
    return R
