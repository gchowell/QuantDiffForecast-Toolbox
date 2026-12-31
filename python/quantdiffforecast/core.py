"""Numerical core: ODE solves, observation curves, objectives and AICc.

Python port of quantdiffODEOptions.m, quantdiffInitialConditions.m,
quantdiffObservationCurve.m, quantdiffObjectiveValue.m, parameterSearchODE.m,
get_nparams.m, getAICc.m, quantdiffEffectiveN.m and
quantdiffAICcCountAdjustment.m.

The MATLAB objective read six global variables (model, params, vars,
method1, timevect, ydata). Here they live in an explicit
:class:`ObjectiveContext`, which also makes parallel bootstrap fits safe.
"""
from __future__ import annotations

import contextlib
import warnings
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np
from scipy.integrate import odeint
from scipy.special import gammaln

from .config import QuantDiffForecastError, check_negative_data, validate_mapping

# ---------------------------------------------------------------------------
# ODE tolerances (quantdiffODEOptions): RelTol 1e-6, AbsTol 1e-8, NonNegative.
# The MATLAB global QDF_ODE_TOL override becomes a context manager.
# ---------------------------------------------------------------------------
# RelTol 1e-8 / AbsTol 1e-10 since v2.2.0 (the Python port of GrowthPredict uses the
# same values). MATLAB solves with ode15s at 1e-6 / 1e-8; with LSODA those values left
# the objective off in the fifth digit: the least-squares fit of the generalized
# logistic model to rows 1-20 of the U.S. mpox series scored 317768.6 at 1e-6 and
# 317792.5 at 1e-8 for the same parameters. The profile id changes with the
# tolerances, so forecasts saved with the former ones are not reused silently.
_ODE_TOL = {"rtol": 1e-8, "atol": 1e-10}
ODE_PROFILE_ID = "quantdiff-consistent-v2"


@contextlib.contextmanager
def ode_tolerances(rtol=None, atol=None):
    """Temporarily replace the ODE tolerances used by every solve."""
    old = dict(_ODE_TOL)
    if rtol is not None:
        _ODE_TOL["rtol"] = float(rtol)
    if atol is not None:
        _ODE_TOL["atol"] = float(atol)
    try:
        yield
    finally:
        _ODE_TOL.update(old)


def ode_profile():
    return {"id": ODE_PROFILE_ID, "solver": "LSODA (scipy.integrate.odeint)",
            "RelTol": _ODE_TOL["rtol"], "AbsTol": _ODE_TOL["atol"], "NonNegative": "all states"}


def solve_ode(fc, tvec, IC, p, extra0=None, rtol=None, atol=None):
    """Integrate dx/dt = fc(t, x, p, extra0) and return states at tvec.

    Replaces ``ode15s(model.fc, timevect, IC, odeset(..., 'NonNegative', ...))``.
    LSODA switches automatically between stiff (BDF) and non-stiff methods.
    MATLAB's NonNegative option is emulated: the right-hand side is evaluated
    at max(x, 0) and a component already at zero is not allowed to decrease.
    Raises QuantDiffForecastError if the solve fails or returns non-finite
    states (the MATLAB code raised 'QuantDiffForecast:InvalidTrajectory').
    """
    tvec = np.asarray(tvec, dtype=float)
    IC = np.asarray(IC, dtype=float)
    rtol = _ODE_TOL["rtol"] if rtol is None else rtol
    atol = _ODE_TOL["atol"] if atol is None else atol

    def rhs(t, x):
        xc = np.maximum(x, 0.0)
        dx = np.asarray(fc(t, xc, p, extra0), dtype=float)
        neg = (x <= 0.0) & (dx < 0.0)
        if neg.any():
            dx = np.where(neg, 0.0, dx)
        return dx

    if tvec.size == 1:
        return IC.reshape(1, -1).copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            F, info = odeint(rhs, IC, tvec, tfirst=True, rtol=rtol, atol=atol,
                             full_output=True, mxstep=20000)
        except Exception as exc:  # model raised
            raise QuantDiffForecastError(
                f"QuantDiffForecast:InvalidTrajectory - ODE solve failed: {exc}") from exc
    if info.get("message", "") != "Integration successful." or not np.all(np.isfinite(F)):
        raise QuantDiffForecastError(
            "QuantDiffForecast:InvalidTrajectory - The ODE solve must return complete "
            "finite real states at the requested times.")
    return np.maximum(F, 0.0)


# ---------------------------------------------------------------------------
# initial conditions and observation curve
# ---------------------------------------------------------------------------
def initial_conditions(z, params, vars):
    """quantdiffInitialConditions: IC for the full optimizer vector
    z = [params, X0 of the fitted states, alpha, d]."""
    z = np.asarray(z, dtype=float)
    nfit = len(vars.fit_index)
    npar = params.num
    if z.size < npar + nfit:
        raise QuantDiffForecastError("QuantDiffForecast:InvalidInitialConditions - "
                                     "parameter vector too short.")
    x0 = z[npar:npar + nfit].copy()
    if vars.initialFcn is not None:
        if not callable(vars.initialFcn):
            raise QuantDiffForecastError("QuantDiffForecast:InvalidInitialFcn - "
                                         "vars.initialFcn must be callable.")
        v = vars
        if getattr(vars, "window", None) is None:
            v = SimpleNamespace(**{k: getattr(vars, k) for k in
                                   ("label", "initial", "fit_index", "fit_diff", "initialFcn")})
            v.window = SimpleNamespace(tstart=1, rows=None, time0=0.0, firstObs=x0.copy(),
                                       priorCum=np.zeros(nfit))
        p = z[:npar].copy()
        x0_arg = x0[0] if nfit == 1 else x0
        try:
            IC = np.asarray(vars.initialFcn(p, x0_arg, v), dtype=float).ravel()
        except QuantDiffForecastError:
            raise
        except Exception as exc:
            raise QuantDiffForecastError(
                f"QuantDiffForecast:InvalidInitialFcn - vars.initialFcn raised: {exc}") from exc
        if IC.size != len(vars.initial):
            raise QuantDiffForecastError(
                f"QuantDiffForecast:InvalidInitialFcn - vars.initialFcn must return "
                f"{len(vars.initial)} values, one per state in vars.label.")
        if not np.all(np.isfinite(IC)) or np.any(IC < 0):
            raise QuantDiffForecastError(
                "QuantDiffForecast:InvalidInitialFcn - vars.initialFcn returned non-finite "
                "or negative initial conditions for this parameter vector.")
    else:
        IC = np.asarray(vars.initial, dtype=float).copy()
    IC[np.asarray(vars.fit_index)] = x0
    return IC


def observation_curve(states, vars):
    """quantdiffObservationCurve: stacked observed series (column-major).
    fit_diff == 1 gives abs([C(1); diff(C)])."""
    validate_mapping(vars)
    return _extract_curve(states, vars)


def _extract_curve(states, vars):
    """Apply a validated mapping to one ODE solution."""
    states = np.asarray(states, dtype=float)
    if states.ndim != 2 or states.size == 0 or not np.all(np.isfinite(states)):
        raise QuantDiffForecastError("QuantDiffForecast:InvalidTrajectory - "
                                     "Observation extraction requires finite states.")
    if states.shape[1] < vars.num and np.any(vars.fit_index >= states.shape[1]):
        raise QuantDiffForecastError("vars.fit_index exceeds the number of state columns.")
    parts = []
    for idx, dif in zip(vars.fit_index, vars.fit_diff):
        v = states[:, idx]
        if dif == 1:
            v = np.abs(np.concatenate(([v[0]], np.diff(v))))
        parts.append(v)
    return np.concatenate(parts)


# ---------------------------------------------------------------------------
# objective values
# ---------------------------------------------------------------------------
def _informative_rows(length, n_series, fix_initial):
    if n_series < 1 or length % n_series:
        raise QuantDiffForecastError("Observations must form equal-length series.")
    keep = np.ones(length, dtype=bool)
    if fix_initial and length:
        keep[::length // n_series] = False
    return keep


def objective_value(fitcurve, observations, method1, alpha, d, n_series=1, fix_initial=False):
    """Score informative rows, omitting data-only likelihood constants.

    A zero count mean is a point mass at zero. Return +Inf for impossible
    data so an optimizer can discard that trial. Never perturb a residual.
    """
    return _objective_value(fitcurve, observations, method1, alpha, d, n_series, fix_initial, False)


def _objective_value(fitcurve, observations, method1, alpha, d, n_series, fix_initial, checked):
    yfit = np.asarray(fitcurve, dtype=float).ravel()
    ydata = np.asarray(observations, dtype=float).ravel()
    if yfit.size == 0 or yfit.size != ydata.size or not (
            np.all(np.isfinite(yfit)) and np.all(np.isfinite(ydata))):
        raise QuantDiffForecastError("QuantDiffForecast:InvalidScoreInput")
    if not checked and method1 in (1, 3, 4, 5) and np.any(ydata < 0):
        raise QuantDiffForecastError("QuantDiffForecast:InvalidScoreInput - negative observation")
    if fix_initial:
        keep = _informative_rows(ydata.size, n_series, True)
        yfit, ydata = yfit[keep], ydata[keep]
    if method1 in (1, 3, 4, 5):
        if np.any(yfit < 0):
            raise QuantDiffForecastError("QuantDiffForecast:InvalidScoreInput")
        if not checked and np.any(ydata != np.floor(ydata)):
            raise QuantDiffForecastError("QuantDiffForecast:InvalidCount - expected integer observations")
        if method1 != 1 and (not np.isfinite(alpha) or alpha < 0):
            raise QuantDiffForecastError("QuantDiffForecast:InvalidDispersion")
        zero = yfit == 0
        if zero.any():
            if np.any(ydata[zero] > 0):
                return np.inf
            yfit, ydata = yfit[~zero], ydata[~zero]
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        if method1 == 0:
            obj = np.sum((ydata - yfit) ** 2)
        elif method1 == 1 or (method1 in (3, 4, 5) and alpha == 0):
            obj = -np.sum(ydata * np.log(yfit) - yfit)
        elif method1 in (3, 4, 5):
            # All three NB models have variance mu + alpha*mu**d. Fix the
            # exponent here for 3 and 4, without fitting another parameter.
            d = 1 if method1 == 3 else 2 if method1 == 4 else d
            # Same likelihood as before, with size m = yfit**(2-d)/alpha and odds
            # v = alpha*yfit**(d-1), evaluated in logs as in quantdiffObjectiveValue.m
            # (v2.2.0). The former form,
            #   gammaln(y+m) - gammaln(m) + ydata*log(v) - (ydata+m)*log(1+v),
            # subtracts two nearly equal log-gammas when m is large (alpha near its
            # lower bound, the Poisson limit): the error is about eps*m*log(m), 1e-5
            # for m = 1e10 and 1e-1 for m = 1e14.
            logOdds = np.log(alpha) + (d - 1) * np.log(yfit)
            logSize = np.log(yfit) - logOdds
            large = logSize > np.log(1e4)
            terms = np.zeros_like(yfit)
            # Size above 1e4: gammaln(m+y) - gammaln(m) - y*log(m) from Stirling's series,
            #   (m+y-1/2)*log1p(y/m) - y + (1/(m+y) - 1/m)/12,
            # whose next term is below 3e-15 for m > 1e4. No difference of large numbers.
            # When the size exceeds floating-point range its correction
            # vanishes for bounded counts. Avoid Inf * log1p(0).
            limit = logSize > np.log(np.finfo(float).max)
            terms[limit] = ydata[limit] * np.log(yfit[limit]) - yfit[limit]
            other = ~large
            large &= ~limit
            mL = np.exp(logSize[large])
            y = ydata[large]
            correction = (mL + y - 0.5) * np.log1p(y / mL) - y + (1 / (mL + y) - 1 / mL) / 12
            v = np.exp(logOdds[large])
            ratio = np.ones_like(v)
            nz = v != 0
            ratio[nz] = np.log1p(v[nz]) / v[nz]
            terms[large] = correction + y * np.log(yfit[large]) - y * np.log1p(v) - yfit[large] * ratio
            # other sizes: keep log(size) even if the size underflows
            lm = logSize[other]
            m = np.exp(lm)
            x = logOdds[other]
            y = ydata[other]
            rising = np.zeros_like(m)
            pos = y > 0
            rising[pos] = gammaln(m[pos] + y[pos]) - gammaln(1 + m[pos]) + lm[pos]
            soft = np.log1p(np.exp(-np.abs(x)))
            terms[other] = rising - ydata[other] * (np.maximum(-x, 0) + soft) - m * (np.maximum(x, 0) + soft)
            obj = -np.sum(terms)
        elif method1 == 6:
            obj = np.sum(np.abs(ydata - yfit))
        else:
            raise QuantDiffForecastError("QuantDiffForecast:UnsupportedMethod")
    obj = float(obj)
    if not np.isfinite(obj):
        raise QuantDiffForecastError("QuantDiffForecast:InvalidObjective")
    return obj


@dataclass
class ObjectiveContext:
    """Everything parameterSearchODE read from globals."""
    model: object
    params: object
    vars: object
    method1: int
    timevect: np.ndarray
    ydata: np.ndarray

    def __post_init__(self):
        # A single fit evaluates this fixed mapping many times.
        validate_mapping(self.vars)
        if self.method1 in (1, 3, 4, 5):
            values = np.asarray(self.ydata).reshape(-1, len(self.vars.fit_index), order="F")
            check_negative_data(self.method1, np.column_stack((self.timevect, values)),
                                range(1, len(values) + 1), "fit_model", fix_initial=self.params.fixI0)

    def evaluate(self, z):
        """Strict evaluation: returns (objective, fitcurve, states, IC); raises
        on an invalid trial (MATLAB: nargout > 1)."""
        z = np.asarray(z, dtype=float)
        nfit = len(self.vars.fit_index)
        alpha = z[self.params.num + nfit]
        d = z[self.params.num + nfit + 1]
        IC = initial_conditions(z, self.params, self.vars)
        states = solve_ode(self.model.fc, self.timevect, IC, z, self.params.extra0)
        fitcurve = _extract_curve(states, self.vars)
        obj = _objective_value(fitcurve, self.ydata, self.method1, alpha, d,
                               nfit, self.params.fixI0, True)
        if not np.isfinite(obj):
            raise QuantDiffForecastError("QuantDiffForecast:InvalidObjective - impossible count at zero mean.")
        return obj, fitcurve, states, IC

    def __call__(self, z):
        """Optimizer interface: Inf for any invalid trial."""
        try:
            return self.evaluate(z)[0]
        except Exception:
            return np.inf


# ---------------------------------------------------------------------------
# sample size, number of parameters, AICc
# ---------------------------------------------------------------------------
def effective_n(nObs, nSeries, fixI0):
    """quantdiffEffectiveN: pinned first points do not count."""
    if nObs % nSeries:
        raise QuantDiffForecastError(
            f"{nObs} observations cannot be split into {nSeries} series of equal length.")
    pinned = nSeries if fixI0 == 1 else 0
    return nObs - pinned, {"nObs": nObs, "nSeries": nSeries, "pinnedPoints": pinned}


def get_nparams(method1, dist1, params_num, fixI0_count):
    n = params_num + fixI0_count
    if method1 in (0, 3, 4, 6):
        n += 1
    elif method1 == 5:
        n += 2
    return n


def get_aicc(method1, dist1, params_num, fixI0_count, fval, n, fvalAdjust=0.0):
    """getAICc: returns (AICc, part1, part2, numparams)."""
    k = get_nparams(method1, dist1, params_num, fixI0_count)
    if n - k - 1 <= 0:
        raise QuantDiffForecastError(
            f"getAICc:tooFewData - AICc needs at least k + 2 data points: n = {n}, k = {k}.")
    corr = 2 * k + (2 * k * (k + 1)) / (n - k - 1)
    if method1 == 0:
        part1 = n * np.log(fval / n)
        part2 = n * np.log(2 * np.pi) + n + corr
    elif method1 == 6:
        part1 = 2 * n * np.log(2 * fval / n)
        part2 = 2 * n + corr
    else:
        part1 = 2 * (fval + fvalAdjust)
        part2 = corr
    return part1 + part2, part1, part2, k


def aicc_count_adjustment(method1, ydata, nSeries, fixI0, alpha=1.0, d=1.0):
    """Restore data-only constants for the rows included in the fitting objective.

    alpha and d are retained for compatibility with existing callers.
    """
    if method1 not in (1, 3, 4, 5):
        return 0.0
    y = np.asarray(ydata, dtype=float).ravel()
    keep = _informative_rows(y.size, nSeries, fixI0)
    if not np.isfinite(y).all() or np.any(y < 0) or np.any(y[keep] != np.floor(y[keep])):
        raise QuantDiffForecastError("QuantDiffForecast:InvalidCount - invalid count for AICc")
    return float(np.sum(gammaln(y[keep] + 1)))
