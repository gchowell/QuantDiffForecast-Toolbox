# QuantDiffForecast for Python

[Compare issued predictive medians on shared held-out targets](../docs/point-benchmark/README.md) using `benchmark_point_scores`.

A Python port of the MATLAB toolbox [QuantDiffForecast](https://github.com/gchowell/QuantDiffForecast-Toolbox) (Chowell, Bleichrodt & Luo, *Statistics in Medicine* 2024, [doi:10.1002/sim.10036](https://doi.org/10.1002/sim.10036)). It fits ODE models to one or more time series, quantifies parameter uncertainty by parametric bootstrap, forecasts with prediction intervals and scores the forecasts.

This document has two parts: **how to use the port**, and **how the conversion was done**, so that you can maintain it, extend it, or port future MATLAB changes yourself.

## Install

Python 3.9 or later. The only dependencies are NumPy, SciPy, pandas, matplotlib and joblib. No MATLAB toolboxes are needed.

```bash
pip install "git+https://github.com/gchowell/QuantDiffForecast-Toolbox.git#subdirectory=python"
```

To work on the code, or to run the tests and demos, install from a clone instead:

```bash
git clone https://github.com/gchowell/QuantDiffForecast-Toolbox.git
cd QuantDiffForecast-Toolbox/python
pip install -e ".[test]"
python -m pytest -q
```

## Example defaults

All 22 MATLAB presets have matching functions in [`quantdiffforecast.examples`](quantdiffforecast/examples/__init__.py). Each returns an independent `Options` object. The names match the MATLAB filenames without `.m`.

- `options_fit()` and `options_forecast()` use the negative-binomial SEIR quick start with 17 observations, 10 optimizer starts and 300 bootstrap datasets. The forecast spans 10 days. The Gaussian and Poisson forecasts use the same bounds, starts and bootstrap count.
- `options_forecast_SEIR_flu1918_IC()` uses windows starting at rows 1, 2 and 3. Pass `tend1=1` to `run_forecasting` for just the first window.
- Both Spain fits use 60 observations and 20 optimizer starts. `options_fit_SEIR1()` uses the first 40 observations of the bundled simulated Poisson series.
- The influenza profile likelihood presets B and E estimate β, κ and γ. Case C estimates β and N. Case F estimates β and the initial observed state.

Archive earlier outputs before rerunning examples because some filenames are unchanged. Regenerate forecasts that used the old defaults before reusing them in comparisons or ensembles. To check the presets, run `python -m pytest -q tests/test_example_defaults.py` from this directory.

## Changes in 2.5.2

`q.compare_forecasts` and `q.run_ensemble` use `baseline_draws=6000` for simulated baselines. Odd counts round up to even. The empirical flat baseline retains 200 values. The Python ensemble plot uses exact quantile bands. `Nens` remains accepted for compatibility, and `q.linear_pool` still uses it when sampling trajectories. In the lower-level `q.forecast_scores` function, `baseline_draws` still accepts a matrix of trajectories.

Rebuild comparisons and ensembles to rescore compatible saved draws, including the calibration WIS used for weights. Rerun individual forecasts to refresh their standalone score files. Run `python -m pytest -q tests/test_forecast_invariance.py` to check both corrections.

## Changes in 2.5.1

`q.run_ensemble` checks all fitted observations before it computes Akaike weights (`"akaike"`, `1` or `0`). Calibration times, response columns in the same order and `params.fixI0` must agree. Selecting a single `fit_index` still uses the joint AICc. Different model states can represent the same observed response. Check the meaning and units of each column.

Methods 1, 3, 4 and 5 use count probabilities. Methods 0 and 6 use continuous densities. The fitting method determines the likelihood scale even if the bootstrap uses a different distribution. Mixing these scales raises `QuantDiffForecastError`. Refit on a common basis or choose `"equal"` for a shared forecast target. The numeric helper `q.ensemble_weights` assumes that its caller has already checked comparability.

Rerun earlier Akaike ensembles with the updated runner. Compatible v2.5.0 forecasts can be reused. See the [validation guide](../docs/validation-2.5.1.md).

## Changes in 2.5.0

- A model parameter is estimated when its `fixed` entry is zero and `UB > LB`. The same rule applies to AICc, bootstrap residual degrees of freedom and profile checks. If a free parameter reaches a bound it still counts. Inspect `opts.params.free_model` for the current model mask.
- For count methods 1, 3, 4 and 5, supply finite nonnegative integers on informative rows and known targets. An observation used only as a fixed initial state can be a nonnegative fraction. A pending outcome can be `np.nan`. Model means and continuous methods retain fractional values.
- In `compare_forecasts`, `summary` counts the model targets in `nTargetsModel` (also `nTargets`) and the subset paired with the baseline in `nTargetsBaseline`. The corresponding `byHorizon` counts are `nWindowsModel` (also `nWindows`) and `nWindowsBaseline`. The `WIS` column uses all common model targets. `relWIS` divides `WIS_paired` by `WIS_baseline` on the paired subset. It is undefined without pairs or when the baseline mean is zero.

See [regression checks](../docs/validation-2.5.0.md) for command lines and expected results.

## Scoring incomplete forecasts

Keep a consecutive unit time index and use `np.nan` for an unavailable held-out value. The coverage through lead *h* requires every outcome from 1 through *h*. Missing values leave later cumulative percentages undefined. An individual lead still gets a score when its observation is available. See the [worked example](../docs/complete-coverage.md). Run `python -m pytest -q tests/test_complete_coverage.py` to check these rules.

## Quick start

```python
import quantdiffforecast as q
from quantdiffforecast.examples import options_forecast_SEIR_flu1918_dist1_3

opts = options_forecast_SEIR_flu1918_dist1_3()
res = q.run_forecasting(opts, 1, 1, 17, 10, seed=1, n_jobs=-1)

print(res.bootstrap_diagnostics)             # one row per calibration window
s = res.windows[0].series[0]
print(s.forecast_table.iloc[17:27])            # held-out days: data, median, LB, UB
print(s.scores_by_horizon.iloc[-1])            # day 10 alone
print(s.performance_forecasting.iloc[-1])      # days 1-10 together
print(res.parameters.T)                        # estimates and 95% bootstrap intervals
```

The equivalent MATLAB session is

```matlab
forecastOptions = @options_forecast_SEIR_flu1918_dist1_3;
rng(1, 'twister');
Run_Forecasting_ODEModel(forecastOptions, 1, 1, 17, 10);
```

By default, the runner writes CSV tables, NumPy archives (`.npz`) and PNG figures to `output/` under the working directory. The package includes three example datasets. Place your own data in `input/` or pass `input_dir=` to your options. The five scripts in `demos/` include a custom model template and a MATLAB comparison.

### Bootstrap diagnostics in v2.4.0

The quick start requests 300 bootstrap datasets. A refit that fails the numerical checks gets up to two retries on the same observations. The runner excludes unresolved refits from inference. Each accepted refit contributes 20 predictive draws when the window is released, for a total of 6,000 if all 300 pass.

Read `res.bootstrap_diagnostics` or the saved `bootstrap-diagnostics-*.csv`. Full acceptance gives `PASS`. The defaults give `PASS WITH WARNING` from 99% to below 100% and `REVIEW` from 95% to below 99%. Treat results flagged for review as provisional. Below 95%, or if the original fit remains unresolved, the runner withholds inference and raises `quantdiffforecast.bootstrap.BootstrapFailure`. Its `audit` attribute records the failure.

Choose thresholds before fitting with `opts.params.bootstrapMinAcceptance` and `opts.params.bootstrapReviewThreshold`. See [bootstrap safeguards](../README.md#bootstrap-safeguards) for the acceptance rules and the 1918 example.

![Ten-day forecast from the first 17 observations of the 1918 San Francisco influenza series](docs/images/forecast.png)

| Task | MATLAB | Python |
| --- | --- | --- |
| Fit without forecasting | `Run_Fit_ODEModel(opts, 1, 1, 17)` | `q.run_fit(opts, 1, 1, 17, seed=1)` |
| Forecast | `Run_Forecasting_ODEModel(opts, 1, 1, 17, 10)` | `q.run_forecasting(opts, 1, 1, 17, 10, seed=1)` |
| Figures | `plotFit_ODEModel`, `plotForecast_ODEModel` | drawn by the runners; or `q.plot_fit(res)`, `q.plot_forecast(res)` |
| Trajectories before fitting | `plotODEModel(opts)` | `q.plot_ode_model(opts)` |
| Profile likelihood | `Run_ProfileLikelihood_ODEModel(opts, 1, 17, struct('paramIndex', 1))` | `q.run_profile_likelihood(opts, 1, 17, paramIndex=[0])` |
| Compare models | `quantdiffCompareForecasts(models, windows, 10, 'Run', true)` | `q.compare_forecasts(models, windows, 10, run=True)` |
| Ensemble | `run_ensemble(models, labels, -1, 17, 10, 'name')` | `q.run_ensemble(models, labels, -1, 17, 10, "name")` |
| Daily empirical baseline (set `baseline_window=7` in custom daily options) | `baselineForecast(calib, 10, 'flat', 200, [], [], 7)` | `q.baseline_forecast(calib, 10, window=7)` |
| Score saved draws | `quantdiffForecastScores(draws, obs, 17, 10)` | `q.forecast_scores(draws, obs, 17, 10)` |
| Simulate | `Run_simulate_ODEModel(opts, 30, 5)` | `q.run_simulate(opts, 30, 5, seed=1)` |
| Parameter recovery | `Run_PracticalIdentifiability_ODEModel(opts, 30, 5, 20, [], dir)` | `q.run_practical_identifiability(opts, 30, 5, replicates=20, output_dir=dir)` |
| Recovery summary | `summarizeIdentifiability(...)` | `q.summarize_identifiability(...)` |

## Your own model and data

A model is a function with the MATLAB signature. An analysis is one `Options` object.

```python
import numpy as np
import quantdiffforecast as q

def SEIR1(t, x, p, extra0=None):          # p = [beta, kappa, gamma, N]; x = [S, E, I, R, C]
    inf = p[0] * x[0] * x[2] / p[3]
    return np.array([-inf, inf - p[1]*x[1], p[1]*x[1] - p[2]*x[2], p[2]*x[2], p[1]*x[1]])

opts = q.Options(
    cadfilename1="curve-flu1918SF", caddisease="1918 Flu", datatype="cases",
    method1=3, dist1=3, numstartpoints=10, B=300,
    model=q.Model(fc=SEIR1, name="SEIR model"),
    params=q.Params(label=[r"\beta", r"\kappa", r"\gamma", "N"],
                    LB=[0.001, 0, 0, 20], UB=[10, 2, 2, 1e6],
                    initial=[0.76, 1/1.9, 1/4.1, 550000],
                    fixed=[0, 1, 1, 1], fixI0=1,
                    composite=lambda P: P[:, 0] / P[:, 2], composite_name="R_0",
                    logscale=True, polish=True),
    vars=q.Vars(label=["S", "E", "I", "R", "C"], initial=[550000 - 4, 0, 4, 0, 4],
                fit_index=[4], fit_diff=[1]),      # 0-based: state C, fitted through its increments
    windowsize1=17, tstart1=1, tend1=1, getperformance=True, forecastingperiod=10,
    baseline_window=7)                             # daily counts: flat baseline = mean of the last 7
```

`baseline_window` defaults to 1 (the last observation). The daily influenza forecast presets set it to 7, like `params.baselineWindow = 7` in the MATLAB options files; without it the `WIS_baseline` and `relWIS` columns differ from the bundled quick start.

Map each observed column to a different state. For example, `fit_index=[2, 4], fit_diff=[0, 1]` observes the level of state 3 and increments of state 5. Pass `fit_index=1` to `compare_forecasts` or `run_ensemble` to select the second observed series. Python uses zero-based positions in code. Both languages write one-based positions in filenames, such as `series-2-fit_index-5-fit_diff-1`. Single-series filenames are unchanged.

Since 2.3.1, methods 3 and 4 use the stable negative binomial likelihood with fixed exponents 1 and 2. A zero count mean gives zero draws and an infinite loss for a positive count. Least squares and absolute deviations retain exact zeros.

With `fixI0=0`, each bootstrap dataset draws a new first observation from the fitted distribution for each series. With `fixI0=1`, each series keeps its observed initial value. To estimate initial states while conditioning bootstrap intervals on the recorded first observations, set `opts.params.conditionBootstrapOnFirst = True`. In every refit, `vars.window.firstObs` contains that replicate’s first row. Run `python -m pytest tests/test_bootstrap_initial.py` from the Python directory to reproduce the Poisson and repeated-dataset checks.

Estimation methods and noise models are unchanged: `method1` 0 (least squares, with `dist1` 0, 1 or 2), 1 (Poisson), 3, 4, 5 (negative binomial with variance μ+αμ, μ+αμ², μ+αμ^d) and 6 (sum of absolute deviations, Laplace noise). `options_fit()` uses method 3, as `options_forecast()` does. After a fit with method 1 the runners call `check_overdispersion`, which warns (`QuantDiffForecast:overdispersion`) when the Pearson dispersion of the data around the fitted curve is above the 99th percentile expected for Poisson data: the Poisson intervals are then too narrow. Window-specific initial conditions use `vars.initialFcn = lambda p, x0, v: [...]`, where `v.window.priorCum[0]` is the count observed before the window.

---

# How the conversion was done

## 1. Follow one analysis through the toolbox

The MATLAB code folder contains about 20,000 lines in 117 files. Every forecast follows the same steps.

```
options  ->  fit one window  ->  bootstrap refits  ->  predictive draws  ->  scores  ->  tables and figures
             (fit_model)        (AddErrorStructure)                       (computeWIS ...)
```

Of these, 22 files are options variants, 17 are tests and test helpers (three of them the smoke-test suites), and the two large runners (`Run_Fit_ODEModel`, `Run_Forecasting_ODEModel`) are the same algorithm with horizon 0 or h. The plotters re-read saved files and redraw. Porting the pipeline once, and expressing the variants as data, is why the Python package is about 4,200 lines.

| MATLAB files | Python module | Contents |
| --- | --- | --- |
| `SEIR1`, `EXP`, `GGM`, `GLM`, `SEIR_unreported`, `R0s*` | `models.py` | ODE right-hand sides and composite functions |
| `options_*.m`, `quantdiffCheck*.m` | `config.py`, `examples/` | `Options`, `Model`, `Params`, `Vars`; validation; the bundled option sets |
| `quantdiffODEOptions`, `quantdiffInitialConditions`, `quantdiffObservationCurve`, `quantdiffObjectiveValue`, `parameterSearchODE`, `getAICc`, `get_nparams`, `quantdiffEffectiveN`, `quantdiffAICcCountAdjustment` | `core.py` | ODE solve, observation curve, the six objectives, AICc |
| `fit_model` | `optimizer.py` | Multi-start bounded optimization with the same scaling, polish and diagnostics |
| `AddErrorStructure`, `estimatePearsonDispersion`, `quantdiffCheckOverdispersion`, `estimateLaplaceScale`, `quantdiffNegativeNoiseShare` | `noise.py` | Bootstrap and predictive noise |
| `computeforecastperformance`, `computeWIS`, `computeQuantiles`, `quantdiffForecastScores`, `computeScoresFromQuantiles`, `qdfForecastTruth`, `qdfIntervalHits` | `scoring.py` | MAE, MSE, coverage, WIS, per-lead scores |
| `baselineForecast` | `baseline.py` | Flat and trend baselines |
| `quantdiffPII`, `boundHitFractions`, `quantileMCSE` (a local function in the runners) | `identifiability.py` | Interval-width and bound diagnostics |
| `Run_Fit_ODEModel`, `Run_Forecasting_ODEModel`, `Run_Forecasting_ODEModel2`, `qdf_forecast_matname` | `runners.py` | One rolling-window engine behind `run_fit` and `run_forecasting` |
| `plotFit_ODEModel`, `plotForecast_ODEModel`, `plotODEModel` | `plotting.py` | matplotlib figures |
| `Run_ProfileLikelihood_ODEModel` | `profile.py` | Adaptive profile walk, crossing refinement, status rules |
| `quantdiffCompareForecasts`, `run_ensemble`, `ensembleWeights`, `getensemble_linearpool_from_curves` | `compare.py` | Model comparison and linear-pool ensembles |
| `Run_simulate_ODEModel`, `Run_PracticalIdentifiability_ODEModel`, `summarizeIdentifiability` | `simulate.py` | Simulation and parameter-recovery studies |
| `qdfTestForecastScores`, `qdfTestInitialConditions`, `qdfTestNoiseAndLikelihood`, `qdfSmokeTest*` | `tests/` | pytest versions of the same checks |

## 2. The translation decisions that matter

Most lines translate mechanically. These nine places do not, and each one changes results if done carelessly.

**Options functions become one object.** A MATLAB options function returns 13 or 15 positional outputs and sets `global method1` as a side effect. In Python, `Options` holds everything, including `method1`. There is no output order to preserve, and one object serves both fitting and forecasting. Variants are made with `opts.copy(B=100, method1=1)` in place of a copied file.

**Globals become an explicit context.** `parameterSearchODE` read six globals (`model params vars method1 timevect ydata`), and `fit_model` copied them to parallel workers by hand. `core.ObjectiveContext` carries the same six values as an object. This is what makes the bootstrap refits safe to run in parallel processes.

**Indexing.** Positions inside arrays are 0-based: `vars.fit_index = [4]` is MATLAB's `5`, and `p[3]` is `p(4)`. Window starts (`tstart1`, `tend1`) remain 1-based row numbers of the data file, because the README, the file names and the scientific description all speak of "rows 1–17". File names still write `fit_index-5`, so MATLAB and Python outputs can be laid side by side.

**`ode15s` becomes LSODA.** `scipy.integrate.odeint` (LSODA) switches between a stiff BDF method and a non-stiff Adams method, at RelTol 1e-8 and AbsTol 1e-10 (version 2.2.0). MATLAB's `ode15s` runs at 1e-6 and 1e-8; with LSODA those values left the objective off in the fifth or sixth digit, so the Python tolerances are tighter, as in the Python port of GrowthPredict. MATLAB's `NonNegative` option has no SciPy equivalent, so `solve_ode` emulates it: the right-hand side is evaluated at `max(x, 0)` and a state at zero is not allowed to decrease. The `QDF_ODE_TOL` global override becomes the context manager `ode_tolerances(rtol, atol)`.

**`fmincon` + `MultiStart` becomes a multi-start L-BFGS-B.** SciPy has no MultiStart, so `fit_model` loops over the same start points (Latin hypercube over the box plus jittered copies of the seed) and keeps the best local solution. Everything that makes the MATLAB optimizer robust is reproduced: free coordinates mapped to the unit box, optional log10 search, objective divided by its value at the seed, failed ODE solves ranked above every valid value, the rescale pass, the stationarity check, the Nelder–Mead polish and the confirmation step. The local solver itself was a judgment call. SciPy's SQP (`SLSQP`) has no step-size stopping rule like fmincon's `StepTolerance`, and on this finite-difference objective one bootstrap refit ran for 185,000 evaluations. L-BFGS-B reaches the same optima (objective values agreeing to six significant digits or better on six test problems) and stops reliably. `params.optimOptions = {"Algorithm": "SLSQP"}` selects SLSQP.

**Quantiles.** `q.predictive_quantiles` selects the first value whose empirical CDF reaches each requested probability. For an even sample this gives the lower middle value at the median. Individual forecasts, baselines and ensembles share that convention. Each member's probability is divided across its draws. Parameter and latent-state intervals still use `scoring.mquantile` with `method="hazen"`.

**Random numbers.** `rng(1, 'twister')` plus the global stream becomes a `numpy.random.Generator` passed explicitly (`seed=1`). `nbinrnd(r, p)` maps to `rng.negative_binomial(r, p)` with the same parameterization, `poissrnd` to `rng.poisson`, `normrnd` to `rng.normal`. Bootstrap datasets and predictive draws are generated in the parent process in a fixed order, and each refit gets its own child seed, so a run gives identical results with 1 or 8 workers. MATLAB and NumPy draw different numbers from the same seed, so bootstrap intervals agree statistically, not digit for digit.

**Column-major order.** MATLAB stacks several observed series with `datac(:)` and `reshape`, which run down columns. NumPy defaults to row order, so those calls carry `order="F"`. This only matters with two or more fitted series, which is why there is a two-series test.

**Files and figures.** `.mat` files become `.npz` with the same variable names (`forecast1`, `forecast2`, `data1`, `datalatest`, `Phatss_model1`, ...). CSV files keep their names and columns. The runners return a `RunResult` object, so plotting takes that object and no longer rebuilds file names. The quantile CSV, which MATLAB writes from the plotter, is written by the runner.

## 3. A syntax crib for porting further code

| MATLAB | Python |
| --- | --- |
| `function dx = f(t, x, p, extra0)` with `dx = zeros(5,1); dx(1,1) = ...` | `def f(t, x, p, extra0=None): return np.array([...])` |
| `p(4)`, `x(1,1)`, `A(end, :)` | `p[3]`, `x[0]`, `A[-1, :]` |
| `i:j` (inclusive) | `range(i, j + 1)`, slice `i-1:j` |
| `@(p, x0, vars) [p(4) - 4, 0, 4, 0, x0]` | `lambda p, x0, v: [p[3] - 4, 0, 4, 0, x0]` |
| `struct('a', 1)`, `s.a` | dataclass or `dict`; `s.a` or `s["a"]` |
| `isfield(s, 'x') && ~isempty(s.x)` | attribute with default `None`; `s.x is not None` |
| `[A; B]`, `[A B]` | `np.vstack([A, B])`, `np.column_stack([A, B])` |
| `x(:)`, `reshape(x, n, m)` | `x.flatten(order="F")`, `x.reshape(n, m, order="F")` |
| `cumsum`, `diff`, `abs([v(1); diff(v)])` | `np.cumsum`, `np.diff`, `np.abs(np.concatenate(([v[0]], np.diff(v))))` |
| `quantile(X', 0.975)'` | `mquantile(X, 0.975, axis=1)` |
| `gammaln`, `chi2inv(1 - a, 1)` | `scipy.special.gammaln`, `scipy.stats.chi2.ppf(1 - a, 1)` |
| `X \ y` | `np.linalg.lstsq(X, y, rcond=None)[0]` |
| `error('Pkg:id', ...)`, `warning('Pkg:id', ...)` | `raise QuantDiffForecastError("Pkg:id - ...")`, `warnings.warn("Pkg:id - ...")` |
| `try ... catch, f = Inf; end` | `try: ... except Exception: return np.inf` |
| `array2table` + `writetable` | `pd.DataFrame(...).to_csv(path, index=False)` |
| `save(f, 'a', 'b')`, `load(f)` | `np.savez_compressed(f, a=a, b=b)`, `np.load(f)` |
| `parfor`, `MultiStart('UseParallel', true)` | `joblib.Parallel(n_jobs=...)` (argument `n_jobs` of the runners) |
| `inputParser` name/value pairs | keyword arguments |
| `tiledlayout`, `nexttile`, `plot`, `hist` | `plt.subplots`, `ax.plot`, `ax.hist` |

## 4. How the port was checked

The table below records historical comparisons from the original Python port. Since version 2.1.0 (Python package 0.1.2 before the version numbers were unified), fixed initial counts are conditioned on during fitting. In the revised 17-observation example with seed 1 and 300 refits, β = 0.7721, α = 1.693, mean WIS = 49.29 and the 95% prediction intervals cover eight of ten held-out counts. The same example in MATLAB with `rng(1, 'twister')` gives β = 0.7721, mean WIS = 46.69 and the same coverage; the WIS difference is of the size seen between Python seeds (49.29, 47.75 and 46.86 for seeds 1 to 3). The conditional point fit was also checked in GNU Octave.

| Check | Reference | Python |
| --- | --- | --- |
| Poisson objective, β = 0.76, N = 550,000, rows 1–17 | −836.7267 | −836.7267 |
| Same, N = 1,000 with S(0) following N | 2670.0961 | 2670.0964 |
| Window-specific example, β = 0.58, I₀ = 8 | −859.7854 | −859.7854 |
| Alternative with I₀ = 5.7, E₀ = 10.4 | −859.9134 | −859.9134 |
| Per-lead WIS, log WIS, block totals, relative WIS (`qdfTestForecastScores`) | 20 constants | agree to 1e-8 |
| Quick start, mean WIS over ten days | about 49 | 48.4 |
| Quick start, 95% interval coverage | 7 of 10 | 7 of 10 |
| Window-specific model, 17 observations, mean WIS; coverage | about 280; 0 of 10 | 279.2; 0 of 10 |
| 20 observations: window-specific vs quick start | about 150 vs 320 | 146.9 vs 316.8 |
| Mean over three origins | about 181 vs 132 | 182.3 vs 130.1 |
| Historical WIS ratio to trend and flat_legacy baselines | 0.30 and 0.11 | 0.30 and 0.11 |
| Coverage: least squares, Poisson, negative binomial | 2, 6, 7 of 10 | 2, 6, 7 of 10 |

The test suite includes the two MATLAB no-fit test files ported one to one, and end-to-end runs of every estimation method, rolling windows, two observed series, comparison, ensemble, profile likelihood, simulation and recovery. A direct MATLAB-versus-Python run on your machine is still worth doing, and `demos/05_compare_with_matlab.py` automates it. Run the quick start in MATLAB, then point the script at MATLAB's output folder. Since version 2.1.0 `plotForecast_ODEModel` rewrites the Forecast CSV with the same columns, so plotting first no longer affects the comparison:

```matlab
rng(1, 'twister');
Run_Forecasting_ODEModel(@options_forecast_SEIR_flu1918_dist1_3, 1, 1, 17, 10);
```

```bash
python demos/05_compare_with_matlab.py "/path/to/forecasting_odemodels code/output"
```

It prints PASS or FAIL for 21 comparisons in three groups:

| Group | What is compared | Expected agreement |
| --- | --- | --- |
| A | Python's likelihood and AICc evaluated at MATLAB's estimates; Python's scores computed on MATLAB's own predictive draws (read from the `.mat` file) | Near exact (1e-3 for AICc, 1e-6 for scores). No random numbers or optimizer are involved, so a failure here is a porting error. |
| B | Point estimates of β, R₀, α and AICc | A few significant digits (0.2% for β). Different optimizers and ODE solvers. |
| C | Bootstrap interval endpoints, prediction limits, MAE, WIS, coverage | Monte Carlo error. The script runs Python with several seeds, measures the seed-to-seed spread, and asks whether MATLAB's value is a plausible member of it. |

## 5. Differences and what is not ported

- **Random streams differ.** Point estimates, objective values and AICc are deterministic and are expected to match to optimizer and ODE-solver tolerance (group B in section 4). Bootstrap intervals and scores match to Monte Carlo error.
- **File names.** One CSV name differs: the parameter-histogram file drops the backslash of a TeX label, so MATLAB's `\beta-histogram-rollingwindow-*.csv` is `beta-histogram-rollingwindow-*.csv` in Python.
- **Local optimizer.** Python uses L-BFGS-B by default. The returned vector has `optimizerExitflag = 1` when converged and `0` otherwise. A failed solver termination cannot establish convergence. The runner checks parameter bounds, the objective, trajectories and predictive draws separately.
- **Parallelism** is over bootstrap refits (`n_jobs`), not over the start points of one fit. `params.useParallel` is accepted and ignored.
- **Bootstrap audit.** In a returned result, `res.windows[i].bootstrap_audit` contains the summary, original fit attempts, bootstrap attempts and acceptance mask. Use `res.windows[i].fit_diagnostics` for the original fit. The saved `bootstraps-ODEModel-*.npz` files store the audit as JSON under `bootstrapAudit`.
- **Profile likelihood**: the `simulate` option (synthetic-data experiment inside the profiler) is not ported; use `run_simulate` to create the data first.
- **`summarize_identifiability`** reports the recovery columns of the MATLAB summary but does not check the noise sidecar files.
- **MATLAB-only scripts.** The figure scripts `make_readme_figures`, `plot_PL_1918_examples` and `plotPracticalIdentifiabilityResults` remain in MATLAB. Their computations are available through the Python functions above. The helpers `GetAdjustedFontSize` and `initialParams` remain MATLAB-only. The standalone Windows/Mac executables were removed in version 2.1.0.
- **Figures** are saved as PNG and closed. Pass `show=True` to a plot function, or call `matplotlib.pyplot.show()`, for interactive windows.

## Citation and license

Please cite the original work: Chowell G, Bleichrodt A, Luo R. Parameter estimation and forecasting with quantified uncertainty for ordinary differential equation models using QuantDiffForecast: A MATLAB toolbox and tutorial. *Statistics in Medicine*. 2024;43(9):1826–1848. doi:10.1002/sim.10036.

Distributed under CC0 1.0 Universal, like the MATLAB toolbox.


### Reusing saved forecasts

Give configurations with different fixed parameters, bounds, observation mappings or bootstrap settings distinct `opts.model.name` values. Separate display labels affect the printed table only. Comparison and ensemble readers check the fitting configuration and the numeric input file, including the outcome rows stored for scoring. They report a mismatch or missing configuration record before scoring. Regenerate pre-2.4.0 forecasts and any 2.4.0 fit or forecast with an equal-bound parameter marked free. Other verified 2.4.0 forecasts can be rescored with `compare_forecasts`. Comparisons and ensembles require configuration version 3, a valid bootstrap audit and a matching series, state and flag. A `BootstrapAudit-*.json` failure record blocks reuse of the earlier forecast until a successful rerun replaces it. The comparison seed controls newly generated runs and simulated baselines. A verified saved member retains its original draws.
