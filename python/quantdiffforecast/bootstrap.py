"""Bootstrap acceptance, retries and per-window audit records."""
from __future__ import annotations

import json
import os
import warnings
from copy import deepcopy
from numbers import Real

import numpy as np
import pandas as pd

from .config import QuantDiffForecastError

DRAWS_PER_FIT = 20


class BootstrapFailure(QuantDiffForecastError):
    """No ordinary inference may be issued for this window."""

    def __init__(self, audit):
        self.audit = audit
        s = audit["summary"]
        reason = (audit["originalAttempts"][-1]["reason"] if not s["originalConverged"]
                  else "insufficient accepted bootstrap refits")
        super().__init__(f"QuantDiffForecast:BootstrapFailed - Window {s['window']}: {reason}. "
                         f"{s['accepted']}/{s['requested']} accepted. Inference withheld.")


def check_policy(params, requested):
    minimum, review = params.bootstrapMinAcceptance, params.bootstrapReviewThreshold
    if (not all(isinstance(x, Real) and not isinstance(x, (bool, np.bool_)) and np.isfinite(x)
                for x in (minimum, review, requested)) or
            not 0 < minimum <= review <= 1 or requested < 1 or int(requested) != requested):
        raise QuantDiffForecastError(
            "Require positive integer B and 0 < bootstrapMinAcceptance <= bootstrapReviewThreshold <= 1.")


def _valid_array(x, shape):
    return np.shape(x) == shape and np.isrealobj(x) and np.all(np.isfinite(x))


def rejection_reason(result, data, n_params, variables, horizon, dt):
    """Use the convergence of the final returned vector, including polish and rescaling."""
    dg = result.diagnostics
    if not isinstance(dg.get("converged"), (bool, np.bool_)) or not dg["converged"]:
        return "unresolved optimizer"
    if not _valid_array([result.fval, dg.get("finalObjective", np.nan)], (2,)):
        return "invalid objective"
    n, nfit = len(data), len(variables.fit_index)
    p = result.P
    lb, ub = dg.get("LB"), dg.get("UB")
    if not all(_valid_array(v, (n_params,)) for v in (p, lb, ub)):
        return "invalid parameters or bounds"
    # Tolerances are relative to the relevant endpoint, never to the full box width.
    if (np.any(lb > ub) or np.any(p < lb - 1e-10 * np.maximum(1, np.abs(lb))) or
            np.any(p > ub + 1e-10 * np.maximum(1, np.abs(ub)))):
        return "out of bounds"
    nt = n + horizon
    if (not _valid_array(result.fitcurve, (n * nfit,)) or
            not _valid_array(result.forecastcurve, (nt * nfit,)) or
            not _valid_array(result.F1, (n, variables.num)) or
            not _valid_array(result.F2, (nt, variables.num))):
        return "invalid or incomplete trajectory"
    grid = dt * np.r_[data[:, 0], data[-1, 0] + np.arange(1, horizon + 1)]
    if not _valid_array(result.timevect2, (nt,)) or not np.allclose(
            result.timevect2, grid, rtol=0, atol=1e-9):
        return "incomplete time grid"
    return ""


def _plain(value):
    """Convert diagnostic values to JSON, including failed objectives."""
    if isinstance(value, dict):
        return {key: _plain(v) for key, v in value.items()}
    if isinstance(value, np.ndarray):
        return _plain(value.tolist())
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, complex):
        return str(value)
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def validated_fit(solver, data, initial, starts, dt, model, params, variables, horizon, method, rng):
    """Retry the identical observations. Only the first call advances the caller's stream."""
    attempts = []
    for attempt, budget in enumerate((starts, max(5, 2 * starts), max(10, 4 * starts))):
        if attempt == 0:
            fit_rng = rng
        elif attempt == 1:
            # Branch deterministically without consuming random numbers reserved for
            # the original run's bootstrap observations or prediction noise.
            retry_rng = np.random.default_rng(deepcopy(rng).integers(2**63 - 1))
            fit_rng = retry_rng
        else:
            fit_rng = retry_rng
        record = {"starts": int(budget), "expandedBudget": attempt == 2}
        try:
            with warnings.catch_warnings(record=True) as notices:
                warnings.simplefilter("always")
                result = solver(data, initial.copy(), budget, dt, model, params, variables,
                                horizon, method, rng=fit_rng, expand_budget=attempt == 2)
            reason = rejection_reason(result, data, len(initial), variables, horizon, dt)
            record["diagnostics"] = _plain({k: v for k, v in result.diagnostics.items()
                                            if k not in ("calibrationTimes", "numericalProfile")})
        except (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as exc:
            reason = f"{type(exc).__name__}: {exc}"
        record.update(accepted=not reason, reason=reason,
                      warnings=[str(w.message) for w in notices])
        attempts.append(record)
        if not reason:
            return result, attempts
    return None, attempts


def status_for(requested, accepted, minimum, review, original_ok=True):
    if not original_ok or requested <= 0 or accepted <= 0 or accepted > requested or accepted / requested < minimum:
        return "FAIL"
    if accepted == requested:
        return "PASS"
    return "REVIEW" if accepted / requested < review else "PASS WITH WARNING"


def window_audit(window, requested, original_attempts, refit_attempts, params):
    original_ok = original_attempts[-1]["accepted"]
    mask = ([attempts[-1]["accepted"] for attempts in refit_attempts]
            if original_ok else [False] * requested)
    initial = sum(len(a) == 1 and a[0]["accepted"] for a in refit_attempts)
    accepted = sum(mask)
    minimum, review = float(params.bootstrapMinAcceptance), float(params.bootstrapReviewThreshold)
    status = status_for(requested, accepted, minimum, review, original_ok)
    summary = dict(window=int(window), requested=requested, initiallyAccepted=initial,
                   retried=sum(len(a) > 1 for a in refit_attempts),
                   recovered=accepted - initial, accepted=accepted, unresolved=requested - accepted,
                   acceptanceRate=accepted / requested, status=status, minAcceptance=minimum,
                   reviewThreshold=review, originalConverged=original_ok,
                   predictiveDraws=0 if status == "FAIL" else DRAWS_PER_FIT * accepted)
    return dict(summary=summary, originalAttempts=original_attempts,
                bootstrapAttempts=refit_attempts, bootstrapAccepted=mask)


def failure_path(path):
    folder, filename = os.path.split(path)
    return os.path.join(folder, filename.replace("Forecast-ODEModel-", "BootstrapAudit-ODEModel-", 1)
                        .removesuffix(".npz") + ".json")


def enforce(audit, paths):
    """Write the audit before failing. Never overwrite an earlier valid forecast with failed data."""
    s = audit["summary"]
    if paths:
        folder, name = os.path.split(paths[0])
        filename = name.replace("Forecast-ODEModel-", "bootstrap-diagnostics-ODEModel-", 1)
        pd.DataFrame([s]).to_csv(os.path.join(folder, filename.removesuffix(".npz") + ".csv"), index=False)
    if s["status"] == "FAIL":
        for path in paths:
            with open(failure_path(path), "w", encoding="utf-8") as f:
                json.dump(audit, f, allow_nan=False)
        raise BootstrapFailure(audit)
    if s["status"] != "PASS":
        warnings.warn(f"QuantDiffForecast:BootstrapAcceptance - Window {s['window']}: "
                      f"{s['status']}, {s['accepted']}/{s['requested']} accepted. "
                      "Unresolved refits excluded." + (" Results are provisional." if s["status"] == "REVIEW" else ""),
                      stacklevel=3)


def valid_summary(s, mask):
    """Use the same count, policy and mask checks for forecasts and recovery."""
    try:
        n, b = s["accepted"], s["requested"]
        recovered, retried = s["recovered"], s["retried"]
        minimum, review = s["minAcceptance"], s["reviewThreshold"]
        if not all(type(i) is int for i in (n, b, recovered, retried)):
            return False
        status = status_for(b, n, minimum, review, s["originalConverged"])
        mask = np.asarray(mask)
        return (s["originalConverged"] is True and 0 < minimum <= review <= 1 and
                status != "FAIL" and s["status"] == status and
                0 <= recovered <= min(n, retried) and n - recovered + retried <= b and
                s["unresolved"] == b - n and s["initiallyAccepted"] == n - recovered and
                s["acceptanceRate"] == n / b and mask.shape == (b,) and
                mask.dtype == bool and mask.sum() == n and
                s["predictiveDraws"] == DRAWS_PER_FIT * n)
    except (KeyError, TypeError, IndexError, ValueError):
        return False


def check_saved_bootstrap(result, path):
    """Protect scoring, comparisons and ensembles from failed, stale or misaligned results."""
    s = result.get("meta", {}).get("bootstrapStatus")
    mask = result.get("bootstrapAccepted")
    if not isinstance(s, dict) or mask is None:
        raise QuantDiffForecastError(f"Unverified forecast {path}. Regenerate it with the current runner.")
    try:
        n, b, status = s["accepted"], s["requested"], s["status"]
        cfg = result["meta"].get("forecast_config")
        valid = (valid_summary(s, mask) and
                 (cfg is None or (isinstance(cfg, dict) and cfg.get("version") == 3)) and
                 result["Phatss_model1"].shape[0] == n and result["fit1"].shape[1] == n and
                 result["forecast1"].shape[1] == n and result["forecast2"].shape[1] == DRAWS_PER_FIT * n and
                 all(np.isrealobj(result[key]) and np.isfinite(result[key]).all()
                     for key in ("Phatss_model1", "fit1", "forecast1", "forecast2")))
    except (KeyError, TypeError, IndexError, ValueError):
        valid = False
    if not valid:
        raise QuantDiffForecastError(f"Invalid bootstrap results in {path}. Regenerate the forecast.")
    if status != "PASS":
        warnings.warn(f"{path}: bootstrap status {status} ({n}/{b} accepted).", stacklevel=3)
