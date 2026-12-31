"""Configuration objects: the Python replacement for the MATLAB options files.

In MATLAB an analysis is configured by an options *function* that returns
13 (fit-type) or 15 (forecast-type) positional outputs and, as a side effect,
sets the global variable ``method1``. In Python a single :class:`Options`
dataclass holds everything, including ``method1``, so there are no globals and
no output-order rules to remember. Fitting runners simply ignore the
forecasting fields.

Indexing conventions (the one place where the port deliberately differs from
MATLAB):

* positions inside arrays are 0-based: ``vars.fit_index = [4]`` selects the
  fifth state (``C`` in the SEIR example), ``p[0]`` is the first parameter in
  a model or ``initialFcn``;
* window starts ``tstart1``/``tend1`` stay 1-based *row numbers* of the data
  file, exactly as in the MATLAB toolbox and its README ("rows 1-17");
* output file names reproduce the MATLAB names, so ``fit_index`` is written
  1-based there (``...-fit_index-5-...``) and files can be compared directly.
"""
from __future__ import annotations

import copy
import os
from dataclasses import dataclass, field
from types import SimpleNamespace
from typing import Any, Callable, Optional, Sequence

import numpy as np

PACKAGE_DIR = os.path.dirname(os.path.abspath(__file__))
BUNDLED_DATA_DIR = os.path.join(PACKAGE_DIR, "data")   # example datasets shipped with the package


def default_input_dir() -> str:
    """./input in the current working folder (MATLAB: the input folder of the
    current folder). Your own data files go here unless input_dir is set."""
    return os.path.join(os.getcwd(), "input")


def default_output_dir() -> str:
    """./output in the current working folder, created on first use."""
    return os.path.join(os.getcwd(), "output")

SUPPORTED_METHODS = (0, 1, 3, 4, 5, 6)


class QuantDiffForecastError(ValueError):
    """Raised for invalid configurations or data (MATLAB error identifiers
    are kept in the message, e.g. 'QuantDiffForecast:UnsupportedMethod')."""


@dataclass
class Model:
    fc: Callable                      # dx = fc(t, x, p, extra0)
    name: str = "model"


@dataclass
class Params:
    label: Sequence[str]
    LB: Sequence[float]
    UB: Sequence[float]
    initial: Sequence[float]
    fixed: Sequence[int]
    fixI0: int = 1
    composite: Optional[Callable] = None
    composite_name: str = ""
    extra0: Any = None
    # optimizer settings (all optional, same meaning as in fit_model.m)
    logscale: bool = True             # v2.2.0: on unless set to False (it was off unless set)
    scaleObjective: bool = True
    optimOptions: Optional[dict] = None
    useParallel: bool = False         # kept for compatibility; use n_jobs in the runners
    polish: bool = False
    polish_gradient_tol: float = 1e-2
    polish_budget: float = 100
    PIIscale: Optional[Sequence[float]] = None
    conditionBootstrapOnFirst: bool = False  # conditional inference with estimated initial states

    bootstrapMinAcceptance: float = 0.95  # withhold inference below this fraction
    bootstrapReviewThreshold: float = 0.99  # mark smaller usable samples provisional

    def __post_init__(self):
        self.label = list(self.label)
        self.LB = np.atleast_1d(np.asarray(self.LB, dtype=float)).copy()
        self.UB = np.atleast_1d(np.asarray(self.UB, dtype=float)).copy()
        self.initial = np.atleast_1d(np.asarray(self.initial, dtype=float)).copy()
        self.fixed = np.atleast_1d(np.asarray(self.fixed, dtype=int)).copy()

    @property
    def num(self) -> int:
        return len(self.label)

    @property
    def free_model(self) -> np.ndarray:
        """Model coordinates with room to vary, excluding initial and noise terms.

        Evaluate on access because options can change after construction. Reaching
        a bound during optimization does not remove a free parameter.
        """
        return ((np.asarray(self.fixed).ravel() == 0) &
                (np.asarray(self.UB).ravel() > np.asarray(self.LB).ravel()))


@dataclass
class Vars:
    label: Sequence[str]
    initial: Sequence[float]
    fit_index: Sequence[int]          # 0-based state positions
    fit_diff: Sequence[int]
    initialFcn: Optional[Callable] = None   # IC = initialFcn(p, x0, vars)
    window: Any = None                # set by the runners (see make_window)

    def __post_init__(self):
        self.label = list(self.label)
        self.initial = np.atleast_1d(np.asarray(self.initial, dtype=float)).copy()
        validate_mapping(self)

    @property
    def num(self) -> int:
        return len(self.label)


def validate_mapping(v: Vars):
    """Validate before converting to integers, including after options edits.

    A state can have only one fitted initial value. Mapping two observations
    to that state would silently replace the first value with the second.
    """
    if np.shape(v.initial) != (v.num,):
        raise QuantDiffForecastError("vars.initial must contain one value per state in vars.label.")
    idx = np.atleast_1d(np.asarray(v.fit_index))
    diff = np.atleast_1d(np.asarray(v.fit_diff))
    if idx.ndim != 1 or diff.ndim != 1 or not idx.size or idx.size != diff.size:
        raise QuantDiffForecastError(
            "vars.fit_index and vars.fit_diff must be nonempty vectors of the same length.")
    if (idx.dtype.kind not in "iuf" or not np.isfinite(idx).all() or
            np.any(idx != np.floor(idx)) or np.any(idx < 0) or np.any(idx >= v.num)):
        raise QuantDiffForecastError("vars.fit_index must hold valid 0-based integer state positions.")
    if len(np.unique(idx)) != idx.size:
        raise QuantDiffForecastError(
            "Duplicate states in vars.fit_index are unsupported. Use a distinct state per series.")
    if diff.dtype.kind not in "biuf" or not np.all((diff == 0) | (diff == 1)):
        raise QuantDiffForecastError("vars.fit_diff must contain only 0 (level) or 1 (increment).")
    v.fit_index = idx.astype(int)
    v.fit_diff = diff.astype(int)


def series_tag(v: Vars, position: int, *, include_position=False) -> str:
    """Filename key for one measured series. MATLAB uses one-based indices."""
    state = f"fit_index-{v.fit_index[position] + 1}"
    if len(v.fit_index) == 1 and not include_position:
        return state
    return f"series-{position + 1}-{state}-fit_diff-{v.fit_diff[position]}"


def series_metadata(v: Vars, position: int) -> dict:
    """Identify this slice within the configuration shared by all series."""
    return {"series_index0": int(position), "fit_index0": int(v.fit_index[position]),
            "fit_diff": int(v.fit_diff[position])}


@dataclass
class Options:
    """All settings of one analysis (fit-type and forecast-type in one)."""
    cadfilename1: str
    caddisease: str
    datatype: str
    method1: int
    dist1: int
    numstartpoints: int
    B: int
    model: Model
    params: Params
    vars: Vars
    windowsize1: int
    tstart1: int = 1
    tend1: int = 1
    printscreen1: bool = True
    getperformance: bool = True
    forecastingperiod: int = 0
    input_dir: Optional[str] = None
    output_dir: Optional[str] = None
    name: str = ""                    # label of the options set (like func2str)
    baseline_window: int = 1           # averaging window for empirical persistence

    def copy(self, **changes) -> "Options":
        o = copy.deepcopy(self)
        for k, v in changes.items():
            setattr(o, k, v)
        return o

    # ---------------------------------------------------------------
    def effective_dist1(self) -> int:
        """For positive method codes the runners set dist1 = method1."""
        return self.method1 if self.method1 > 0 else self.dist1

    def input_path(self) -> str:
        fname = self.cadfilename1
        if not fname.lower().endswith(".txt"):
            fname = fname + ".txt"
        if self.input_dir:
            return os.path.join(self.input_dir, fname)
        local = os.path.join(default_input_dir(), fname)
        bundled = os.path.join(BUNDLED_DATA_DIR, fname)
        # a file in ./input wins; the bundled example datasets are the fallback
        return local if os.path.isfile(local) or not os.path.isfile(bundled) else bundled

    def cadfilename_txt(self) -> str:
        f = self.cadfilename1
        return f if f.lower().endswith(".txt") else f + ".txt"

    def outdir(self) -> str:
        d = self.output_dir or default_output_dir()
        os.makedirs(d, exist_ok=True)
        return d


# ---------------------------------------------------------------------------
# validation helpers (quantdiffCheckMethod, quantdiffCheckNegativeData, ...)
# ---------------------------------------------------------------------------
def check_method(method1, caller="QuantDiffForecast"):
    if method1 is None:
        raise QuantDiffForecastError(
            f"QuantDiffForecast:UnsupportedMethod - {caller}: method1 is empty.")
    if method1 not in SUPPORTED_METHODS:
        hint = ""
        if method1 == 2:
            hint = (" For least squares with negative binomial bootstrap noise "
                    "(VAR = factor*mean) set method1 = 0 and dist1 = 2.")
        raise QuantDiffForecastError(
            f"QuantDiffForecast:UnsupportedMethod - {caller}: method1 = {method1} is "
            "not supported; use 0 (least squares), 1 (Poisson), 3, 4 or 5 "
            f"(negative binomial) or 6 (SAD/Laplace).{hint}")


def check_negative_data(method1, data, rows_1based, caller="QuantDiffForecast", *,
                        fix_initial=False, horizon=0, row_offset=0):
    """Check count likelihood inputs before fitting or aggregating observed targets.

    rows_1based spans the union of consecutive calibration windows. Only its
    first row can be exclusively a fixed state. Later starts already occur
    as informative counts in the preceding window. The last horizon rows
    beyond calibration are target-only and can contain pending NaNs.
    """
    if method1 not in (1, 3, 4, 5):
        return
    rows = np.asarray([r for r in rows_1based if 1 <= r <= data.shape[0]], dtype=int)
    if not rows.size:
        return
    last = int(rows.max())
    targets = np.arange(last + 1, min(last + horizon, data.shape[0]) + 1, dtype=int)
    rows = np.concatenate((rows, targets))
    vals = data[rows - 1, 1:]
    fractional = vals != np.floor(vals)
    if fix_initial:
        fractional[0] = False
    bad = (~np.isfinite(vals) | (vals < 0) | fractional)
    bad[rows > last] &= ~np.isnan(vals[rows > last])
    if not bad.any():
        return
    rr, cc = np.nonzero(bad)
    details = []
    for i, j in zip(rr[:10], cc[:10]):
        r = rows[i]
        details.append(f"  row {r + row_offset} (time {data[r-1,0]:g}), series {j+1}: {vals[i,j]:.17g}")
    if rr.size > 10:
        details.append(f"  ... and {rr.size - 10} more")
    code = "NegativeCounts" if np.any(vals[bad] < 0) else "InvalidCount"
    raise QuantDiffForecastError(
        f"QuantDiffForecast:{code} - {caller}: method {method1} requires finite nonnegative "
        "integer observations. Fixed initial states must be finite and nonnegative. "
        "Only pending forecast targets may be NaN.\n" + "\n".join(details))


def check_initial_states(vars: Vars, last_window_start, caller="QuantDiffForecast"):
    """Warn when later windows restart unfitted states from vars.initial."""
    import warnings
    flagged = (last_window_start > 1 and len(vars.initial) > len(vars.fit_index)
               and vars.initialFcn is None)
    if flagged:
        warnings.warn(
            f"QuantDiffForecast:rollingInitialStates - {caller}: calibration windows start "
            f"as late as row {last_window_start}, but the "
            f"{len(vars.initial) - len(vars.fit_index)} state(s) that are not fitted start "
            "every window from vars.initial. Set vars.initialFcn so the initial "
            "conditions follow the window (vars.window.priorCum holds the counts observed "
            "before it), or use windows that all start at row 1.", stacklevel=2)
    return flagged


def validate_options(opts: Options, caller="QuantDiffForecast"):
    p = opts.params
    check_method(opts.method1, caller)
    n = p.num
    if not (len(p.fixed) == n and len(p.LB) == n and len(p.UB) == n and len(p.initial) == n):
        raise QuantDiffForecastError(
            "one or more parameter vectors do not match the number of parameters (len(params.label))")
    for j in range(n):
        if p.initial[j] < p.LB[j] or p.initial[j] > p.UB[j]:
            raise QuantDiffForecastError(
                "values in params.initial should lie within their parameter bounds "
                "defined by params.LB and params.UB")
    validate_mapping(opts.vars)


def load_data(opts: Options) -> np.ndarray:
    path = opts.input_path()
    if not os.path.isfile(path):
        raise FileNotFoundError(f'File "{path}" not found in the specified directory.')
    data = np.loadtxt(path, ndmin=2)
    if data.size == 0:
        raise QuantDiffForecastError("The dataset is empty")
    nser = data.shape[1] - 1
    if not (len(opts.vars.fit_index) == len(opts.vars.fit_diff) == nser):
        raise QuantDiffForecastError(
            "The number of state variables in the data file should be consistent with "
            "the dimensions of vars.fit_index and vars.fit_diff")
    return data


def make_window(data: np.ndarray, tstart_row: int, windowsize: int, DT: float = 1.0):
    """vars.window for the calibration window starting at 1-based row tstart_row."""
    i0 = tstart_row - 1
    rows = np.arange(tstart_row, tstart_row + windowsize)
    datac = data[i0:i0 + windowsize, 1:]
    return SimpleNamespace(
        tstart=tstart_row, rows=rows, time0=DT * data[i0, 0],
        firstObs=datac[0, :].copy(),
        priorCum=data[:i0, 1:].sum(axis=0) if i0 > 0 else np.zeros(data.shape[1] - 1))
