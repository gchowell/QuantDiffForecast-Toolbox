# QuantDiffForecast

QuantDiffForecast fits ordinary differential equation (ODE) models to one or more observed time series in MATLAB. It estimates parameters, generates short-term forecasts with prediction intervals, and evaluates forecasts against held-out observations. The quick start uses daily influenza counts from San Francisco in 1918. A second example fits reported COVID-19 cases in Spain. You can use your own model by specifying its equations and how each observed series relates to a model state.

**Latest release [v2.5.1](https://github.com/gchowell/QuantDiffForecast-Toolbox/releases/tag/v2.5.1)** · [Changelog](CHANGELOG.md) · [Validation results](#validation-results) · [Upgrading from an earlier version](#outputs)

Version 2.5.1 checks that models use comparable likelihoods and observations before assigning [Akaike ensemble weights](#baselines-and-forecast-ensembles).

**Example defaults on `main`.** MATLAB and Python now share all 22 example presets. Both default forecasts use the negative-binomial model with 300 bootstrap datasets. These changes and the updated [MATLAB figures and scores](#example-visualizations) came after the v2.5.1 release. [Python presets](python/README.md#example-defaults)

[Quick start](#quick-start) · [Bootstrap safeguards](#bootstrap-safeguards) · [Use your own data](#using-your-own-data) · [Forecast evaluation](#read-a-forecast-score) · [Compare forecasts](#compare-models-across-forecast-origins) · [Initial conditions](#initial-conditions-for-each-window) · [Profile likelihood](#profile-likelihood) · [Parameter recovery](#practical-identifiability-simulations) · [Output files](#outputs) · [Figures](#example-visualizations) · [Published tutorial](https://doi.org/10.1002/sim.10036) · [Video tutorial](https://www.youtube.com/watch?v=eyyX63H12sY&t=41s)

## Requirements and installation

The MATLAB source requires **Optimization Toolbox** (`fmincon`), **Global Optimization Toolbox** (`MultiStart`), and **Statistics and Machine Learning Toolbox** (probability distributions and random sampling). **Parallel Computing Toolbox** is optional for parallel optimization and simulation studies.

Download the ZIP from the repository’s **Code** menu, or clone it in a terminal.

```bash
git clone https://github.com/gchowell/QuantDiffForecast-Toolbox.git
```

In MATLAB, set **Current Folder** to the repository root and run the following. Examples below assume the code folder is your current folder. The runners create `output/` there.

```matlab
codeDir = fullfile(pwd, 'forecasting_odemodels code');
assert(isfolder(codeDir), 'Set Current Folder to the repository root first.');
addpath(codeDir);
cd(codeDir);
```

For a short installation check, run `qdfSmokeTest(2)`. It fits and plots a forecast using 20 bootstrap datasets and prints a verdict. The full example below uses 300. [Smoke test](forecasting_odemodels%20code/qdfSmokeTest.m)

## Python version

A Python port of the toolbox is in [`python/`](python/). It runs the same workflows (fitting, forecasting, forecast scores, model comparison, ensembles, profile likelihood and simulation studies) with NumPy, SciPy, pandas, matplotlib and joblib, and needs no MATLAB toolboxes. Install it with Python 3.9 or later:

```bash
pip install "git+https://github.com/gchowell/QuantDiffForecast-Toolbox.git#subdirectory=python"
```

The quick start below is the Python equivalent of `Run_Forecasting_ODEModel(@options_forecast_SEIR_flu1918_dist1_3, 1, 1, 17, 10)`:

```python
import quantdiffforecast as q
from quantdiffforecast.examples import options_forecast_SEIR_flu1918_dist1_3

res = q.run_forecasting(options_forecast_SEIR_flu1918_dist1_3(), 1, 1, 17, 10, seed=1)
print(res.bootstrap_diagnostics)
print(res.windows[0].series[0].performance_forecasting)
```

Python writes results to `output/` in the working directory by default. It uses `.npz` files for numerical results and JSON for failed forecast audits. The CSV exports follow the MATLAB conventions. Python drops the backslash from parameter labels such as `\beta` in histogram filenames.

The MATLAB and Python optimizers and random number generators differ, so retry counts, intervals and scores can vary even with the same seed. For the [1918 influenza example](#check-the-1918-influenza-example), the v2.4.0 comparison gave the same point estimates to the precision shown. Python recovered two refits on retry and accepted all 300. Use [the comparison script](python/demos/05_compare_with_matlab.py) for a broader check. See the [Python guide](python/README.md) for the function table and custom models.

## Quick start

### Forecast ten days from the first 17 observations

The bundled susceptible–exposed–infectious–recovered (SEIR) model fits daily counts to increments of state 5, which accumulates transitions from exposed to infectious. It estimates the transmission rate β and negative-binomial dispersion α. The progression rate κ, recovery rate γ and population size N are fixed. The first observed count sets the initial value of state 5. [Data](forecasting_odemodels%20code/input/curve-flu1918SF.txt) · [Model equations](forecasting_odemodels%20code/SEIR1.m) · [Forecast options](forecasting_odemodels%20code/options_forecast_SEIR_flu1918_dist1_3.m)

```matlab
forecastOptions = @options_forecast_SEIR_flu1918_dist1_3;
rng(1, 'twister');
Run_Forecasting_ODEModel(forecastOptions, 1, 1, 17, 10);
```

The two `1` arguments select one window starting at row 1. The runner requests 300 bootstrap datasets. Each accepted refit contributes 20 predictive draws, including observation noise. If all 300 are accepted, the forecast contains 6,000 draws. The [window status](#bootstrap-safeguards) reports the actual count.

| Period | MATLAB rows | Time labels in the file | Observed counts at the endpoints |
| --- | --- | --- | --- |
| Calibration | 1–17 | 0–16 | 4 and 58 |
| Held-out forecast targets | 18–27 | 17–26 | 124 and 1,104 |

Read the predictions alongside the score for day 10 alone and the average score over all ten held-out days.

```matlab
suffix = ['model_name-SEIR model-fit_index-5-fixI0-1-method-3-dist-3-' ...
          'tstart-1-tend-1-calibrationperiod-17-horizon-10-1918 Flu-cases.csv'];
trajectory = readtable(fullfile('output', ['Forecast-' suffix]));
scores = readtable(fullfile('output', ['performance-forecasting-' suffix]));
byLead = readtable(fullfile('output', ['scores-byhorizon-' suffix]));
disp(trajectory(18:27, {'time','data','median','LB','UB','model_median'}))
disp(byLead(end, {'horizon','observed','median','abs_error','cover95','WIS'}))  % day 10
disp(scores(end, :))   % days 1–10
```

`median`, `LB` and `UB` summarize predicted observations (median and central 95% prediction interval). `model_median` summarizes the refitted model trajectories before observation noise is added. The forecast plotter preserves both median columns. [Forecast runner](forecasting_odemodels%20code/Run_Forecasting_ODEModel.m) · [Forecast plotter](forecasting_odemodels%20code/plotForecast_ODEModel.m)

### Fit parameters without forecasting

Use the fitting runner when the analysis ends at the last calibration observation. It accepts a fitting-options function. The forecast example above performs its own fit.

```matlab
fitOptions = @options_fit_SEIR_flu1918_dist1_3;
rng(1, 'twister');
Run_Fit_ODEModel(fitOptions, 1, 1, 17);
plotFit_ODEModel(fitOptions, 1, 1, 17);
```

To inspect trajectories before fitting, use `plotODEModel(fitOptions)`. With no arguments, each MATLAB runner uses the same settings as its corresponding quick start. Both use negative-binomial likelihood (method 3), 300 bootstrap datasets and `numstartpoints = 10`. The fit and forecast use different starting values and lower bounds for β. [Named fit options](forecasting_odemodels%20code/options_fit_SEIR_flu1918_dist1_3.m) · [Default fit](forecasting_odemodels%20code/options_fit.m) · [Default forecast](forecasting_odemodels%20code/options_forecast.m)

The Spain example fits reported cases using an SEIR model with an unreported infectious compartment. Both MATLAB presets use the first 60 observations and 20 optimizer starts. Run `Run_Fit_ODEModel(@options_fit_SEIR_unreported_covid_spain_dist1_3, 1, 1, 60)` for the negative-binomial fit. A Poisson fit is also provided. [Spain data](forecasting_odemodels%20code/input/curve-cases-covid-spain.txt) · [Negative-binomial options](forecasting_odemodels%20code/options_fit_SEIR_unreported_covid_spain_dist1_3.m) · [Poisson options](forecasting_odemodels%20code/options_fit_SEIR_unreported_covid_spain_dist1_1.m)

## Bootstrap safeguards

Read the `status` column in `bootstrap-diagnostics-*.csv` for each calibration window. In Python, `res.bootstrap_diagnostics` collects the same summaries across windows. The acceptance rate is the number of accepted datasets divided by the number requested (`B`). A successful retry counts once.

| Status | Default acceptance rate | Accepted with B = 300 | How to use the result |
| --- | --- | ---: | --- |
| `PASS` | 100% | 300 | All requested datasets contributed, including any recovered on retry. |
| `PASS WITH WARNING` | At least 99% and below 100% | 297–299 | Results use the accepted subset. Check the reasons for the exclusions. |
| `REVIEW` | At least 95% and below 99% | 285–296 | Results are provisional. Inspect unresolved fits before reporting intervals or scores. |
| `FAIL` | Below 95% | 0–284 | The runner withholds inference for this window and saves diagnostics when output is enabled. |

**The original fit must also pass.** If the fit to the observed data remains unresolved, the runner stops before generating bootstrap datasets. A `PASS` confirms numerical acceptance. Evaluate forecast coverage separately on held-out observations and use [simulation studies](#practical-identifiability-simulations) to check parameter interval coverage.

### How retries work

The optimizer must converge at the parameter values it returns. The runner checks that the objective is finite, the parameters lie within the bounds for that dataset, and the trajectories are finite and complete on the requested time grid. A valid optimum at a bound remains eligible. A refit also needs valid predictive draws.

For an unresolved bootstrap fit, the runner retries the **same simulated dataset**. It sets the starting-point budget to 1, then 5, then 10, increasing solver limits on the final attempt. The optimizer can add seed and perturbed starts. No replacement dataset is drawn. When a window meets the minimum threshold, its parameter intervals, derived quantities, bound-hit fractions, Monte Carlo errors, forecasts and scores all use the same accepted subset.

To investigate exclusions, inspect `numericalAudit.bootstrapAttempts` in the MATLAB bootstrap file or `res.windows[0].bootstrap_audit["bootstrapAttempts"]` for the first Python window. The `bootstrapAccepted` mask refers to the original dataset order. Saved estimates and trajectories already contain only accepted refits, so applying the mask again would misalign them.

### Check the 1918 influenza example

Run these commands from the MATLAB code folder with `qdfTestBootstrap1918.m` installed. The controlled check injects failures. The forecast check runs the SEIR model with seed 1, method 3, 17 calibration days, a 10-day horizon and 300 bootstrap datasets. It writes separate outputs under the model name `SEIR-1918-QC`. Save open figures first because the forecast runner closes them.

```matlab
C = qdfTestBootstrap1918('controlled');
disp(struct2table(C))

S = qdfTestBootstrap1918('forecast');
disp(struct2table(S))
```

The controlled check should end with `All controlled safeguard checks passed.` Its four cases accept 20/20, 99/100, 19/20 and 18/20 datasets, respectively. The deliberate `FAIL` in the last case verifies that the runner releases zero draws.

**MATLAB v2.5.0 result — `PASS`.** The original fit converged with transmission rate **β = 0.7721** and negative-binomial dispersion **α = 1.693**. All 300 bootstrap refits passed on the first attempt. The check verified 300 model trajectories and 6,000 predictive draws, each spanning 17 calibration days and 10 forecast days. This checks numerical convergence and the saved forecast arrays. To assess forecast accuracy, [score the held-out observations](#read-a-forecast-score).

## Using your own data

1. Place a numeric, header-free `.txt` file in the [input folder](forecasting_odemodels%20code/input/). The first column is a consecutive, unit-spaced time index. Each remaining column holds one observed series. Use the observation interval as the time unit for the ODE rates. Use complete calibration data. In held-out rows keep every time index and enter `NaN` for any pending outcome.
2. Copy the fit or forecast options file from the quick start. Rename both the file and its first function declaration, keep the output list, and set `cadfilename1` to the input filename. The runners append `.txt` if omitted. Give the analysis a distinct `model.name` so its exports are easy to identify.
3. Map the observed columns to model states, in the same order as the file. Set the model, bounds and observation model in [Configuration](#configuration), then pass the copied options function to the corresponding runner.

### Match observations to model states

For example, suppose the input has columns `time`, `infectious prevalence` and `new cases`. If state 3 is current prevalence and state 5 accumulates new cases, use the following mapping.

```matlab
vars.fit_index = [3, 5];
vars.fit_diff  = [0, 1];
```

| Observed series | Flag | What the toolbox compares with the data |
| --- | ---: | --- |
| State level, such as prevalence or cumulative cases | `0` | The state value at each observation time. |
| Count per interval, such as daily new cases | `1` | `abs([C(1); diff(C)])` for the selected state `C`. The first value uses the initial state. Later values use absolute increments. |

For daily incidence, supply daily counts and choose a nondecreasing cumulative model state. For cumulative observations, use a level mapping. The runner reads each observed column as supplied. For Poisson and negative-binomial methods (1, 3, 4 and 5), every observation used in the likelihood and every known target must be a finite nonnegative integer. Checks run before aggregation. Keep pending targets as `NaN`. A first observation used only as a fixed initial state may be fractional, but it must be finite and nonnegative. If that row also contributes to fitting another window, it must be an integer. Fitted means can be fractional. Methods 0 and 6 allow continuous responses. [Observation mapping](forecasting_odemodels%20code/quantdiffObservationCurve.m)

Map each observed column to a distinct state. For example, assigning both columns to state 5 would assign two initial values to a single state. Both implementations reject that mapping before fitting, even if the flags differ.

For a count likelihood, a predicted mean of zero makes a zero observation certain. A positive observation at that mean has infinite negative log likelihood and rules out the trial parameters. The check applies after conditioning on fixed initial observations. Sampling a zero mean returns zero for every count draw. Least squares and absolute deviations use the fitted values directly, including zeros.

## Rolling windows and forecast horizons

`tstart1` and `tend1` are the first and last **window-start row indices**, inclusive. The MATLAB preset below uses three successive windows by default. To run just the first window, change the third argument from 3 to 1 in both calls.

```matlab
opts = @options_forecast_SEIR_flu1918_IC;
rng(1, 'twister');
Run_Forecasting_ODEModel(opts, 1, 3, 17, 10);
plotForecast_ODEModel(opts, 1, 3, 17, 10);
```

The last window fits rows 3–19 and forecasts rows 20–29. With `getperformance = 1`, evaluation requires data through row `tend1 + windowsize1 - 1 + forecastingperiod`. If the runner shortens `tend1` to fit the data, use the reported end index in the plotter. To forecast from the **last observation** of an `N`-row series, set `getperformance = 0` in a copy of the forecast options and pass `N - windowsize1 + 1` as both window-start arguments. For example, a 17-row window ending at row 63 starts at row 47. A 10-step forecast then covers rows 64–73. The forecast CSV records every target time from `timevect2`, including future rows. The `data` field is missing until an observation is available.

### Initial conditions for each window

In the quick start, the first observation sets the fitted state $C(0)$ and `vars.initial` supplies the other states. A later window using those options would restart with the same four infectious individuals as row 1. The runners issue `QuantDiffForecast:rollingInitialStates` when a window starts after row 1, the model has unfitted states and the options omit an initial-condition function.

The rolling example above uses `vars.initialFcn = @(p, x0, vars) ...` to initialize each window. Here `p` contains the current model parameters and `x0` contains the starting values of the fitted states. Return one finite, real, nonnegative value per state in `vars.label` order. The toolbox then sets the states indexed by `vars.fit_index` to `x0`. With `params.fixI0 = 1`, these entries equal the first observations in the window. With `params.fixI0 = 0`, they are estimated.

For the 1918 example, $I(0)$ is estimated, $E(0)$ is approximated by the first daily count divided by κ, and $R(0)$ is approximated by the number of cases reported before the window. The susceptible count is the remainder of the population. For your own model, `vars.window` provides the start row (`tstart`), calibration rows (`rows`), first time label (`time0`), first observations (`firstObs`) and the sum of each observed series over preceding rows (`priorCum`). The interpretation of that sum as removals is specific to this example. The example shows how to initialize later windows. It is not consistently the better forecaster for this series, as the comparison below shows. [1918 options](forecasting_odemodels%20code/options_forecast_SEIR_flu1918_IC.m) · [Initial-condition function](forecasting_odemodels%20code/quantdiffInitialConditions.m)

### Read a forecast score

Forecast trajectory CSVs include `predictive_median` (the issued 0.50 quantile after observation noise), `model_median` (before observation noise), and `point_forecast` (the value used for MAE, MSE and RMSE). The numeric flag `point_score_uses_model_median` is 1 for the model median and 0 for the predictive median. This toolbox uses the issued predictive median for single models and ensembles. Negative predictive medians are set to zero before point scoring. Regenerate historical member forecasts with the current runner before building a new ensemble. To reproduce MAE and MSE through lead *h*, take the mean absolute and mean squared differences between `data` and `point_forecast` over forecast rows 1 through *h* after calibration.

For cross-toolbox MAE and MSE, use the [issued-median benchmark](docs/point-benchmark/README.md). It scores all supplied forecast files on the same held-out observations and reports the number of shared targets.

In the single-origin score table, `WIS_at_lead` scores the target at lead *h*. `WIS_through_lead` averages target scores from lead 1 through *h* for the same model and origin. Both use the 23 issued quantiles, including the median, after negative quantiles are set to zero. The table also reports absolute and squared error and 95% interval coverage for each target alongside their running means. Coverage is expressed as a percentage in the explicitly labeled columns. The flat reference has its own `WIS_baseline_at_lead` and `WIS_baseline_through_lead` columns. With aggregated targets, each lead denotes one block.

**Missing forecast observations.** Reporting coverage through lead *h* requires every outcome from 1 through *h*. If lead 2 is missing, cumulative coverage is `NaN` from lead 2 onward. An observed lead 3 still receives its own score. A recorded zero is a real observation. Keep the time row for an unreported outcome and put `NaN` in the value column. Scoring rejects skipped, repeated or out-of-order target times. [Worked example and tests](docs/complete-coverage.md)

Run the median regression with `testPointForecastMedians` in the MATLAB code directory. Run the WIS regression with `testIssuedWIS` in the MATLAB code directory or `python -m pytest tests/test_issued_wis.py` in the Python directory.

With `getperformance = 1` and a time row for each requested forecast step, `Run_Forecasting_ODEModel` writes two score tables per fitted series and origin. WIS is the weighted interval score. Lower WIS indicates a better probabilistic forecast on the same targets.

| Evaluation question | File | Interpretation of row 10 |
| --- | --- | --- |
| How accurate was the forecast **on day 10**? | `scores-byhorizon-*.csv` | The observed count, issued median, absolute and squared error, and `WIS_at_lead` for day 10. `WIS_through_lead` averages the first ten targets. `cover50` and `cover95` are 0/1 indicators for that observation. |
| How accurate were the forecasts **over days 1–10**? | `performance-forecasting-*.csv` | Mean absolute error (MAE), mean squared error (MSE), 95% prediction interval coverage (%) and mean WIS across the ten targets. The baseline comparison figure uses this cumulative WIS. |

The per-horizon table also reports `WIS_log`, computed after clipping negative values to zero and transforming observations and draws with `log1p`. When the runner can generate a flat baseline, `WIS_baseline` gives its score and `relWIS` gives the model-to-baseline ratio. For a positive baseline WIS, a ratio below 1 favors the model. [Per-horizon scoring](forecasting_odemodels%20code/quantdiffForecastScores.m) · [Cumulative point scores](forecasting_odemodels%20code/computeforecastperformance.m) · [Cumulative WIS](forecasting_odemodels%20code/computeWIS.m)

### Compare models across forecast origins

Compare the two SEIR initializations on the same observations. The rows of `windows` are `[first calibration row, number of calibration rows]`. These three expanding windows all begin at row 1. Each produces a ten-day forecast.

```matlab
models = {@options_forecast_SEIR_flu1918_dist1_3, @options_forecast_SEIR_flu1918_IC};
labels = {'Quick-start SEIR', 'Window-specific SEIR'};
windows = [1 14; 1 17; 1 20];
R = quantdiffCompareForecasts(models, windows, 10, 'Labels', labels, ...
    'Baseline', 'flat', 'Run', true, 'Seed', 1, 'Name', 'flu1918');
disp(R.byHorizon(R.byHorizon.horizon == 10, :))   % day 10 across origins
disp(R.summary)   % all shared targets
```

The following scores describe the earlier release, which included the fixed first count in the likelihood. Regenerating the forecasts with conditional fitting can change the numerical results. On this series neither initialization wins at every origin. The window-specific model fits the calibration rows more closely, yet from the 14- and 17-observation origins it forecasts worse than the quick-start model. From the 17-observation origin, its mean WIS over the ten held-out days is about 280, against 49 for the quick-start model, and its 95% prediction intervals contain none of the ten counts, against seven. From the 20-observation origin the ranking reverses, with a mean WIS of about 150 against 320. Averaged over the three origins, its mean WIS is about 181 against 132. A closer fit to the calibration rows does not imply a better forecast, and one origin is not enough to rank models.

Run [`R = qdfExampleComparisons()`](forecasting_odemodels%20code/qdfExampleComparisons.m) in MATLAB to compare the two initializations at all three origins. At the 17-observation origin it also compares Gaussian, Poisson and negative-binomial forecasts and combines the two count forecasts using four weighting rules.

Comparisons and ensembles check the saved settings, input data, selected series and bootstrap audit before reusing a forecast. A missing single-window forecast can be generated with the run option. Rerun the forecast explicitly if its configuration differs or its bootstrap audit is missing or invalid. Preserve a historical run under a separate output location before replacing it. By default, `'Run', false` requires saved files. Give each model configuration a distinct `model.name` when changing settings, such as the bootstrap count, that do not appear in filenames. For files from a rolling run such as `Run_Forecasting_ODEModel(opts, 1, 3, 17, 10)`, use `[1 17; 2 17; 3 17]` and `'Tend', 3` to match the saved filenames. For multiple observed series, `'FitIndex', 2` selects the second fitted series.

`R.perHorizon` has one row per model, origin and target. `R.byHorizon` averages over origins for each lead, and `R.summary` averages over targets with finite WIS for every model. Missing baseline intervals leave those scores intact. Summary coverage still requires all requested observations.

| Comparison fields | Interpretation |
| --- | --- |
| `nTargetsModel` and `nWindowsModel` | Common model targets overall and common windows at each lead. The original `nTargets` and `nWindows` columns report these same counts. |
| `nTargetsBaseline` and `nWindowsBaseline` | Common targets and windows that also have a baseline WIS. |
| `WIS_paired` and `WIS_baseline` | Mean model and baseline scores on this paired subset. |
| `relWIS` | `WIS_paired / WIS_baseline`. The ratio is `NaN` when the subset is empty or the mean baseline WIS is zero. |

For daily counts, use `'Aggregate', 7` to score weekly totals. The scorer sums each predictive trajectory and the observations over successive seven-day blocks before scoring. A 14-day horizon gives two weekly targets. With a ten-day horizon, only the first seven days form a complete block. [Model comparison](forecasting_odemodels%20code/quantdiffCompareForecasts.m)

### Baselines and forecast ensembles

The comparison and ensemble runners use 6,000 draws for simulated baselines by default. Set `'BaselineDraws', 6000` in MATLAB or `baseline_draws=6000` in Python to choose the sample size for `trend` and `flat_legacy`. Odd counts round up to form pairs. The empirical flat baseline always uses 200 values. For a fixed seed, changing the member order, number of member draws or `Nens` leaves the baseline unchanged. MATLAB uses `Nens` only for plotted trajectories. Python plots the exact quantile bands. The low-level scoring functions still take a matrix of baseline draws.

Individual forecasts, baselines and ensembles use the first value whose cumulative probability reaches the requested level. With equally weighted draws this selects rank $\lceil np\rceil$ for $0 < p \le 1$, including the lower middle value at the median for even $n$. In a pool, each of member $i$'s $M_i$ draws has probability $w_i/M_i$. The same predictive quantiles determine the reported point forecast, intervals, coverage and WIS.

The flat baseline uses the trailing seven-observation mean for daily counts and the last observation for weekly or annual targets. For a custom options file set `params.baselineWindow` explicitly (default 1 for unlabeled time steps). Its 200 deterministic values per lead use symmetrized historical errors of that lead, clamped at zero. With fewer than five errors it borrows the longest eligible shorter lead, or reports unavailable interval scores. With `Aggregate > 1`, it uses complete block totals aligned to the origin and a window of one total. `flat_legacy` reproduces the older last-observation baseline with resampled increments. The trend baseline extrapolates a log-linear fit to the last seven observations by default. Select `'Baseline', 'flat'`, `'flat_legacy'`, `'trend'` or `'none'` in the comparison above. For a single saved forecast, `quantdiffForecastScores` accepts the predictive draws (`forecast2`), the matching two-column observations (`[time, value]`), calibration length and horizon. For custom scoring, `'BaselineDraws'` accepts joint trajectories. For an empirical baseline with aggregated targets, pass the second output of `qdfEmpiricalTargets(calib(:,2),horizon,window,aggregate,200)` as `'BaselineTargetDraws'`. [Baseline implementation](forecasting_odemodels%20code/baselineForecast.m)

<details>
<summary>Score a baseline directly for the quick-start forecast</summary>

```matlab
data = load(fullfile('input', 'curve-flu1918SF.txt'));
calib = data(1:17, :);
baselineDraws = baselineForecast(calib, 10, 'flat', 200, [], [], 7);
[~, baselineWIS] = computeWIS(calib, data, baselineDraws, 10);
relativeWIS = scores.WIS(end) / baselineWIS(end, 2)
```

This uses the quick-start `scores` table and the same ten held-out counts. To match the gallery’s trend baseline, replace the `baselineDraws` assignment with `baselineDraws = baselineForecast(calib, 10, 'trend', 6000, 1)` and rerun the last two lines.

</details>

To combine the forecasts from the comparison above, reuse its saved 17-observation fits. This example gives the two models equal weight.

```matlab
E = run_ensemble(models, labels, -1, 17, 10, 'flu1918-equal', 'Plot', false);
disp(E.weights)
disp(E.relWIS_ens)   % relative WIS against the flat and trend baselines
```

The bundled pooling function combines member predictive distributions for the same series, window and horizon. It computes ensemble scores from the exact quantiles of the weighted empirical distribution. Weight codes are `-1` for equal weights, `0` or `1` for Akaike weights, `2` for inverse calibration WIS and `3` for softmax calibration WIS. [Ensemble runner](forecasting_odemodels%20code/run_ensemble.m) · [Pooling function](forecasting_odemodels%20code/getensemble_linearpool_from_curves.m) · [Weight definitions](forecasting_odemodels%20code/ensembleWeights.m)

**When can I use Akaike weights?** Each member must score the same data. The runner compares the calibration times and every observed column in the same order, including columns outside the selected forecast series. It also checks the saved calibration window and the start row of its AICc. Models may have different equations, numbers of parameters and state indices. Confirm that the observed columns have the same meaning and units in every model.

- Use the same `params.fixI0` for every member. In a 17-day window with one response, fixing the first value gives 16 scored observations. Estimating that value gives 17. AICc differences across these fits cannot be used to weight the forecasts.
- Compare count probability masses (methods 1, 3, 4 and 5) with other count probabilities, or continuous densities (methods 0 and 6) with other densities. Method 0 uses a Gaussian likelihood even when `dist1` specifies count noise for the bootstrap.
- An incompatible comparison stops with `QuantDiffForecast:IncompatibleAICc`. Refit the members on a common basis, or select `'equal'` explicitly if they forecast the same target. The low-level `ensembleWeights` function takes numbers alone, so its caller must check comparability.

The ensemble runner accepts numeric codes or rule names. Use `equal` (−1), `akaike` (1, with 0 as a legacy alias), `inverse_calibration_wis` (2), or `softmax_calibration_wis` (3). For selected members with calibration scores `s`, code 2 normalizes `1/s` and code 3 normalizes `exp(-s/median(s))`. Both require one finite, strictly positive calibration WIS per member. Each origin uses its own calibration window. Each `ensemble-weights*.csv` lists the member, weight code, rule, normalized weight, AICc, and calibration WIS. An unavailable calibration score is recorded as NaN for rules that use other inputs. The pool retains every draw when member draw counts differ. Earlier QuantDiffForecast versions could substitute equal weights when a calibration WIS was invalid. Select `equal` explicitly to obtain equal weights.

## Profile likelihood

To ask how tightly the observed data constrain a parameter, fix it at successive values and reoptimize the remaining estimated quantities. This example profiles β over the first 17 observations and reestimates negative-binomial dispersion at each point. The profiler performs its own reference fit. [Profile-likelihood runner](forecasting_odemodels%20code/Run_ProfileLikelihood_ODEModel.m) · [Raue et al. (2009)](https://doi.org/10.1093/bioinformatics/btp358)

```matlab
rng(1, 'twister');
opts = struct('paramIndex', 1, 'alpha', 0.05, 'numstartpoints', 3);
PL = Run_ProfileLikelihood_ODEModel(@options_fit_SEIR_flu1918_dist1_3, 1, 17, opts);
disp(PL.referenceStatus)
disp(PL.param(1).status)
disp(PL.param(1).CI)
```

`opts.alpha` sets the significance level for the likelihood-ratio threshold. Read the approximate 95% confidence interval with the reference status and the profile plot. An endpoint at a search bound can reflect the chosen bound. If the optimizer failed or exhausted its search budget, inspect `stopReason` and the explored range before reporting an endpoint. The flatness index (`FI`) is the largest deviance at points free of flagged nuisance-parameter bounds divided by the threshold. A value near zero means the likelihood changed little across those points. Structural identifiability requires a separate analysis.

For a comparison across observation windows and choices of free parameters, run `plot_PL_1918_examples`. The script clears the workspace and produces a 12-panel figure from six configurations, including a simulated series with known parameters. In case C, both β and population size $N$ are estimated, and $S(0)$ follows each trial value of $N$. The first 17 observations favor a small population that is inconsistent with subsequent case counts. Here, interpreting the early slowdown as susceptible depletion gives a misleading estimate of population size. [Case C options](forecasting_odemodels%20code/options_fit_SEIR_flu1918_PL_C.m) · [Profile examples](forecasting_odemodels%20code/plot_PL_1918_examples.m)

## Practical identifiability simulations

To evaluate recovery under a specified observation design, simulate series with known parameter values, refit each series and check how often its bootstrap interval contains the truth. The bundled exponential-growth study estimates the growth rate `r` and dispersion α. Its generating values are `r = 0.18` and `α = 5`, with negative-binomial variance $\mu + 5\mu$. [Study script](forecasting_odemodels%20code/plotPracticalIdentifiabilityResults.m) · [Study options](forecasting_odemodels%20code/options_forecast_PII_EXPO_r_dist1_3.m)

Edit **USER SETTINGS** in `plotPracticalIdentifiabilityResults.m`, then run the script by name. It clears the workspace at startup. The shipped settings compare windows of 30, 40 and 50 observations, with 20 simulated datasets per window and 300 requested bootstrap refits per dataset. The replicate number seeds the simulation across window lengths, so comparisons by replicate are paired. For a short check of this workflow, `qdfSmokeTest3(1)` uses two replicates at one window length.

```matlab
plotPracticalIdentifiabilityResults
```

The replicate runner scores point errors, interval coverage and WIS from the predictive draws that include observation noise. Open `output/EXP_Negbin3-alpha5_W30-10-50/recovery_summary.csv` for the parameter recovery results. Each row represents one parameter and one window length.

| Question | Columns to read | Interpretation |
| --- | --- | --- |
| How many replicates contributed? | `files`, `converged` | Result files found and replicates eligible for the summary. Coverage uses the eligible replicates. |
| Which replicates need attention? | `bootstrap_excluded`, `bootstrap_review`, `bootstrap_warning` | The first counts failed or unverified replicates. The other two count included replicates flagged for review or a warning. |
| How many refits contributed? | `bootstrap_accepted`, `bootstrap_requested` | Totals across the included replicates for this window length. |
| Are the estimates close to the truth? | `truth`, `bias_MLE`, `RMSE_MLE`, `bias_bootmedian` | Bias measures systematic error. RMSE also reflects variability. Compare the fitted point estimate with the bootstrap median for evidence of skew or boundary effects. |
| Do the intervals cover the truth? | `coverage95`, `coverage_MCSE` | Empirical coverage is a **fraction**. With 20 eligible replicates, one missed interval changes coverage by 0.05. |
| How wide are the intervals? | `PII_scale`, `median_PII`, `median_rangeFrac`, `frac_bound_hits` | Interpret width on the selected scale and check how often estimates accumulate at optimizer bounds. |

In the default study, **read `median_rangeFrac` for `r`** because its optimizer bounds are [0, 10]. For α, the lower bound is positive, so read `median_PII`. A failed bootstrap excludes that replicate and allows independent replicates to continue. With `run_flag = true`, the MATLAB study script checks existing results before skipping them. Use `run_flag = false` to summarize verified results without refitting.

Use a distinct results folder and simulated-input base name (`cadfilename1`) when changing the truth, constraints or bootstrap settings. The MATLAB study checks companion `-noise.mat` records for Poisson and likelihood-based negative-binomial simulations. A noise mismatch excludes the replicate. A missing noise record triggers a warning, while a missing bootstrap audit excludes the replicate. [Recovery summary implementation](forecasting_odemodels%20code/summarizeIdentifiability.m)

<details>
<summary>Interval-width measures and simulation options</summary>

For bootstrap interval endpoints $L,U$ and optimizer bounds $L_b,U_b$, the reported measures are as follows.

| Measure | Definition |
| --- | --- |
| Parameter identifiability index (PII), stored as `SCI` | $\log_{10}(U/L)$ when both endpoints are positive. A value of 1 means the interval spans a factor of ten. `n_PII_undefined` counts replicates without a defined log width. |
| `PII_rangeFrac` | $(U-L)/(U_b-L_b)$, clipped to [0, 1] for a free parameter. A value of 0.8 means the interval covers 80% of its allowed linear range. |
| `PII_box`, `PII_ratio` | The log span of positive optimizer bounds and the interval’s share of that span. On the range-fraction scale, `PII_ratio` equals `PII_rangeFrac`. |
| `fracLB`, `fracUB` | Fractions of bootstrap estimates at the lower and upper bounds, using a tolerance of 0.1% of each bound’s magnitude. `frac_bound_hits` counts the fraction of replicates with `fracLB + fracUB > 0.05`. |

Set `params.PIIscale` by parameter slot to `1` (log width), `0` (range fraction) or `NaN` (automatic). Read width alongside coverage and bound hits. Bootstrap estimates concentrated at one bound can give a narrow interval with poor coverage. [Index definitions](forecasting_odemodels%20code/quantdiffPII.m) · [Bound-hit definitions](forecasting_odemodels%20code/boundHitFractions.m)

To simulate one dataset without fitting, or to fit selected replicates directly, use a forecast-type options function.

```matlab
studyOpts = @options_forecast_PII_EXPO_r_dist1_3;
rng(1, 'twister');
[states, observations, noiseTruth] = Run_simulate_ODEModel(studyOpts, 30, 5);
outDir = fullfile(pwd, 'output', 'EXP_Negbin3-alpha5_W30');
Run_PracticalIdentifiability_ODEModel(studyOpts, 30, 5, 2, [], outDir);
```

The simulator returns noise-free states, a matrix of time and noisy observations, and the generating noise settings. For method 5, choose the bundled method-5 options and pass `[alpha d]` as the noise factor for variance $\mu+\alpha\mu^d$. A scalar sets $d=1$. An empty noise factor uses `[0.5 1.5]` for method 5. [Simulator](forecasting_odemodels%20code/Run_simulate_ODEModel.m) · [Replicate runner](forecasting_odemodels%20code/Run_PracticalIdentifiability_ODEModel.m) · [Method-5 options](forecasting_odemodels%20code/options_forecast_PII_EXPO_r_dist1_5.m)

</details>

## Configuration

The fitting and profile runners expect a fit-type options function (13 outputs). Forecasting, simulation and parameter recovery use a forecast-type function (15 outputs). Keep the output order when you copy a template. Explicit window and horizon arguments in a runner call override the corresponding options.

| Setting | What to specify |
| --- | --- |
| `cadfilename1`, `caddisease`, `datatype` | Input filename, dataset label and observed quantity. The labels appear in output filenames. |
| `model.fc`, `model.name` | ODE function handle and a label for this model or analysis. |
| `params.label`, `params.initial`, `params.LB`, `params.UB` | Parameter names, starting values and finite bounds in the order used by the ODE. Starting values must lie within the bounds. |
| `params.fixed`, `params.fixI0` | `fixed = 1` holds the corresponding parameter at its initial value. `fixI0 = 1` pins each fitted state’s initial value to its first observation. To estimate a parameter, set its `fixed` entry to `0` and give it distinct bounds. Set `fixI0 = 0` to estimate the fitted states’ initial values. With estimated initial values, each bootstrap dataset draws the first observation of every series from its fitted observation distribution. With pinned initial values, it retains the recorded first observations. |
| `params.conditionBootstrapOnFirst` | Optional, default false. With `fixI0 = 0`, set this to true to retain each recorded first observation during bootstrap refitting and in-sample predictive draws. The initial state is still estimated. Intervals then condition on those observations and can collapse when only the first count informs a parameter. |
| `vars.label`, `vars.initial`, `vars.fit_index`, `vars.fit_diff` | State names, initial conditions, observed-state indices and level/increment flags. |
| `vars.initialFcn` (optional) | Function of the current parameters, fitted initial values and calibration window. See [Initial conditions for each window](#initial-conditions-for-each-window). |
| `params.composite`, `params.composite_name`, `params.extra0` | Optional derived-quantity function and label, and extra data passed to the ODE. Set the function to `[]` when unused. |
| `method1`, `dist1` | Fitting objective and observation-noise model. The options function sets the global `method1`. See the combinations below. |
| `B`, `numstartpoints` | Requested bootstrap datasets per window and starting-point budget for the original fit. The optimizer also adds seed and perturbed starts. |
| `params.bootstrapMinAcceptance` | Minimum accepted fraction for releasing results. Default `0.95`. |
| `params.bootstrapReviewThreshold` | A window that meets the minimum but falls below this fraction receives `REVIEW`. Default `0.99`. |
| `windowsize1`, `forecastingperiod`, `tstart1`, `tend1` | Calibration length, forecast length, first window-start row and last window-start row. |
| `getperformance`, `printscreen1` | Enable forecast evaluation/export and selected displays, respectively. Some scoring and console output also occur with these flags off. |

Both thresholds are optional. Set them in the MATLAB options function or on `opts.params` in Python. Use fractions satisfying `0 < bootstrapMinAcceptance <= bootstrapReviewThreshold <= 1`. Choose them before running the analysis and report any changes to the [defaults](#bootstrap-safeguards).

### Estimation methods and observation models

| `method1` | `dist1` | Fitting objective | Noise for bootstrap and prediction |
| ---: | ---: | --- | --- |
| 0 | 0 | Least squares | Gaussian |
| 0 | 1 | Least squares | Poisson |
| 0 | 2 | Least squares | Negative binomial with variance `factor1 * mu` estimated from Pearson residuals |
| 1 | 1 | Poisson likelihood | Poisson with variance $\mu$ |
| 3 | 3 | Negative-binomial likelihood | Variance $\mu+\alpha\mu$ |
| 4 | 4 | Negative-binomial likelihood | Variance $\mu+\alpha\mu^2$ |
| 5 | 5 | Negative-binomial likelihood | Variance $\mu+\alpha\mu^d$ |
| 6 | 6 | Sum of absolute deviations | Laplace with scale estimated from absolute residuals |

Here $\mu$ is the predicted observation, $\alpha$ is dispersion and $d$ is the variance exponent. For positive method codes, the runners set `dist1 = method1`. For method 0, all three noise choices produce the same unweighted least-squares objective. Code 2 is available only for `dist1`. If its estimated variance-to-mean factor is unavailable or at most one, that window uses Poisson draws and retains `dist-2` in filenames. Gaussian and Laplace noise can yield negative draws. The runners warn when the expected negative fraction exceeds 5% and record it in `noiseLog`.

**Poisson fits of over-dispersed counts.** A Poisson likelihood assumes that the variance equals the mean. Counts that are more variable still give valid estimates of the curve, but the bootstrap datasets are drawn with Poisson noise, so parameter and prediction intervals are too narrow, by about $\sqrt{\phi}$ when the variance is $\phi\mu$. After every fit with method 1 the runners compute the Pearson dispersion $\phi$ of the data around the fitted curve and issue the warning `QuantDiffForecast:overdispersion` when it exceeds the 99th percentile expected for Poisson data (1.93 with 18 residual degrees of freedom, 1.52 with 50). The warning changes no result. A large $\phi$ can also reflect a curve that does not follow the data, and it is estimated from few points, so read $\sqrt{\phi}$ as a guide. For the first 17 observations of the 1918 series the Poisson fit has $\phi = 6.0$; with 300 bootstrap datasets (Python package, seed 1) its 95% interval for β is 0.753 to 0.790, against 0.744 to 0.803 under method 3. Use method 3, 4 or 5 for such data. The check is not sensitive in short windows: with 17 observations it detects a variance of twice the mean in about 40% of fits, so the absence of a warning does not show that a Poisson model is adequate. [Over-dispersion check](forecasting_odemodels%20code/quantdiffCheckOverdispersion.m) [Pearson dispersion](forecasting_odemodels%20code/estimatePearsonDispersion.m) · [Laplace scale](forecasting_odemodels%20code/estimateLaplaceScale.m) · [Negative-draw diagnostic](forecasting_odemodels%20code/quantdiffNegativeNoiseShare.m)

<details>
<summary>Optimizer settings and AICc</summary>

The named quick-start options and the default forecast options enable parallel local fits, log-scale search and polishing. Set `params.useParallel = false` in a copy for serial fitting. If a parallel pool is unavailable, the optimizer falls back to serial execution. With `params.logscale = true`, free coordinates with positive lower bounds are searched on a log scale and reported in their original units.

| Optional field | Default when omitted | Purpose |
| --- | --- | --- |
| `params.useParallel` | `false` | Parallel local fits |
| `params.logscale` | `true` | Log-scale search of the coordinates with a positive lower bound. Set `false` for a linear search. The default was `false` before version 2.2.0 |
| `params.optimOptions` | `[]` | Override selected `fmincon` settings |
| `params.polish` | `false` | Try Nelder–Mead refinement and retain an improved objective |
| `params.polish_gradient_tol`, `params.polish_budget` | `1e-2`, `100` | Refinement gradient threshold and evaluation budget per free parameter |

An explicitly fixed model parameter and one fixed in advance by equal bounds both contribute zero to the parameter count. An estimate that reaches one end of a nonzero interval still counts. The same rule governs the calibration-length check, AICc, profile likelihood and residual degrees of freedom. In a Gaussian bootstrap the variance is $\mathrm{SSE}/(n_{\mathrm{eff}}-p)$, where $p$ counts fitted model parameters and estimated initial states. AICc counts an additional variance parameter.

For $s$ observed series and $W$ rows per series, the effective sample size is $s(W-1)$ when initial observations are pinned and $sW$ when the initial values are estimated. The corrected Akaike information criterion (AICc) requires at least $k+2$ informative observations for $k$ estimated quantities. The quick start has 16 informative observations and two estimated quantities (β and α). Least-squares AICc includes one Gaussian variance regardless of bootstrap noise. Method 6 uses the Laplace likelihood and counts its scale. With `fixI0 = 1`, the first observation of each fitted series sets its starting value. Fitting, profile likelihood and bootstrap refits score the subsequent observations. With `fixI0 = 0`, they score every observation, including the first. Count-likelihood AICc restores the log-factorial constants for exactly the scored observations. Compare AICc values for the same responses, calibration rows, initial-value treatment and likelihood scale. [Optimizer](forecasting_odemodels%20code/fit_model.m) · [AICc](forecasting_odemodels%20code/getAICc.m) · [Effective sample size](forecasting_odemodels%20code/quantdiffEffectiveN.m)

</details>

## Outputs

**Using the updated examples in MATLAB or Python.** Archive previous results first. Older and current settings can share filenames. If you saved a default forecast with 100 bootstrap datasets or a Poisson forecast with 200, rerun it with the current 300 before rebuilding comparisons or ensembles.

**Upgrading to 2.5.2.** Rerun comparisons and ensembles to rescore compatible saved draws. Both ensemble runners recompute calibration WIS before weighting the members. To refresh standalone score files, rerun the individual forecasts. The gallery and earlier validation results predate the new predictive quantile rule. Parameter and latent-state intervals keep their previous convention.

**Upgrading to 2.5.1.** Run `run_ensemble` again for earlier Akaike ensembles. You can reuse compatible v2.5.0 member forecasts. Existing ensemble files remain on disk if a new comparison is rejected.

**Upgrading to 2.5.0.** If any model parameter has `fixed = 0` and identical lower and upper bounds, regenerate its fits, bootstrap runs and forecasts. Comparisons and ensembles check the updated configuration for those models. Other valid 2.4.0 forecasts can be rescored. Run the comparison again to obtain the paired WIS and sample sizes. If upgrading from before 2.4.0, regenerate fits, forecasts and recovery replicates to include configuration version 3 and the bootstrap audit. Preserve earlier results in a separate folder.

If a saved rerun fails the bootstrap checks, a `BootstrapAudit-*` file blocks reuse of the previous forecast even if its file is still present. Inspect the failure record and rerun the same configuration successfully to clear the block. MATLAB reports `QuantDiffForecast:BootstrapFailed`. Python raises `quantdiffforecast.bootstrap.BootstrapFailure` and stores the diagnostics in the exception’s `audit` attribute.

Single-series filenames stay the same. For multi-series files, the second series in the example above uses `series-2-fit_index-5-fit_diff-1`. The fields identify the observed column after time, the model state, and its level or increment flag. Filenames use one-based positions in both languages. Joint outputs use the first member's state and flag. Each model's input file is resolved using its own mapping.

All paths below are relative to `forecasting_odemodels code/output/`. A forecast trajectory is saved for each observed series and window. For parameter estimates, start with the parameter CSV and then check the corresponding MAT file for convergence and bound diagnostics.

| File or prefix | What it contains |
| --- | --- |
| `bootstrap-diagnostics-*.csv` | One record per window with requested, initially accepted, retried, recovered, accepted and unresolved counts, acceptance rate, thresholds, original fit status, final status and predictive draw count. |
| `BootstrapAudit-*.mat` | MATLAB failure record with the window audit. Python saves a `BootstrapAudit-*.json` record for a failed forecast. |
| `Forecast-model_name-*.csv` | Observations, 95% prediction limits, both medians, and the point forecast used for scoring. |
| `performance-calibration-*.csv`, `performance-forecasting-*.csv` | MAE, MSE, 95% prediction interval coverage (%) and WIS. Row `h` of the forecasting file summarizes leads 1 through `h` at one origin. |
| `scores-byhorizon-*.csv` | One forecast lead per row for a single model and origin. Includes individual errors, coverage indicators, WIS, log-scale WIS and, when available, flat-baseline scores. |
| `scores-comparison-<name>-perhorizon.csv`, `-byhorizon.csv`, `-summary.csv` | Model comparison at each target, by lead across origins, and across all shared targets. `quantdiffCompareForecasts` writes these by default. |
| `quantile-*.csv`, `StateVars-*.csv` | The plotter exports 23 predictive quantiles from 0.01 to 0.99. State files summarize bootstrap trajectories. In rolling runs, successive windows reuse the same state CSV filename. Run one start at a time to keep one state CSV per origin. |
| `parameters-rollingwindow-*.csv`, `parameters-composite-*.csv` | Point estimates from the observed data and 2.5th/97.5th bootstrap percentiles. For a derived quantity, the central estimate is its value at the observed-data fit. |
| `AICc-*.csv` | AICc, its two additive components and the count of estimated quantities. See [Interpreting AICc exports](#interpreting-aicc-exports). |
| `<label>-histogram-rollingwindow-*.csv` | Ten-bin histogram of the bootstrap estimates of each estimated model parameter and window. `BinEdges` holds the bin centers and `Counts` the bin counts. The prefix is the parameter label, for example `\beta`. Written when `printscreen1 = 1`. |
| `SCIs-rollingwindow-*.csv`, `PII*-rollingwindow-*.csv` | Log width, optimizer-box width, normalized width, range fraction, selected scale and bound-hit fractions. |
| `MCSEs-rollingwindow-*.csv` | Monte Carlo standard errors of interval endpoints and log width, estimated by resampling the accepted bootstrap estimates 500 times. `_SE_bootmean` is the standard error of the bootstrap mean. |
| `bootstraps-ODEModel-*.mat`, `parameters-ODEModel-*.mat` | Accepted estimates, noise details and the bootstrap audit in the former. Parameter summaries, `param_bootmedian`, `estimOutsideCI` and optimizer diagnostics (`numericalAudit`) in the latter. |
| `Forecast-ODEModel-*.mat` | Saved forecast with `bootstrapStatus` and `bootstrapAccepted`. For each accepted refit, `forecast1` contains one model trajectory for this series and `forecast2` contains 20 draws with observation noise. |
| `PLsummary-*.csv`, `PLprofile-param-*.csv`, `PL-*.mat` | Profile intervals and status, pointwise profiles and the full profile result. The default run also saves a PNG. |
| `results_W<W>_rep<r>.mat`, `recovery_summary.csv` | Results for each simulated replicate and the recovery summary in the study folder. |

Save the seed, options file, release or source revision, and outputs together. Changing `B`, acceptance thresholds, parameter bounds or optimizer settings can reuse the same filenames. Give each configuration a distinct `model.name` or use separate output folders.

### Interpreting AICc exports

The rolling AICc table reports `neg2_log_likelihood` and `complexity_penalty`. Their sum is AICc. The penalty is 2k + 2k(k+1)/(n_eff−k−1), where k counts estimated quantities and n_eff counts informative observations. Compare fits on the same response, observation rows and initial-condition convention. The Gaussian and Laplace legacy columns place normalization constants in `AICc part2`. Use the named columns for cross-toolbox comparisons. Older MATLAB workspaces without a verifiable informative sample size report missing components for these two methods.

## Adding a model

Place the ODE function in the code folder. It takes four inputs (time, states, parameters and `params.extra0`) and returns a column vector of derivatives in state order. The solver enforces nonnegative states. The bundled exponential-growth model is a complete one-state example. [EXP.m](forecasting_odemodels%20code/EXP.m) · [SEIR1.m](forecasting_odemodels%20code/SEIR1.m) · [Solver settings](forecasting_odemodels%20code/quantdiffODEOptions.m)

For example, copy a quick-start options function, rename it, and replace the model-specific assignments with the following to fit increments of $C$ under $dC/dt=rC$ using the existing `EXP.m`. Retain the data, estimation and window settings from the template. For your own equations, replace `@EXP` with a handle to your four-input function.

```matlab
model.fc = @EXP;
model.name = 'Exponential growth';
params.label = {'r'};
params.initial = 0.1;
params.LB = 0;
params.UB = 1;
params.fixed = 0;
params.fixI0 = 1;
params.composite = [];
params.composite_name = '';
params.extra0 = [];

vars.label = {'C'};
vars.initial = 4;
vars.fit_index = 1;
vars.fit_diff = 1;
```

A composite function receives a matrix with one row per parameter draw and returns one value per row. The bundled SEIR example computes $R_0=\beta/\gamma$ across those rows. [Composite example](forecasting_odemodels%20code/R0s.m)

## Example visualizations

The first four figures show an example fit to the 1918 San Francisco influenza series. In the fit and forecast panels, the first 17 observations cover days 0–16 and the ten held-out observations cover days 17–26. In plots labeled $C'(t)$, a plotted value represents the daily increment of the cumulative case state. These are the toolbox's own displays, drawn by the fit and forecast plotters. `make_readme_figures` saves them together with the four comparisons below.

<table>
  <tr>
    <td width="50%" align="center">
      <img src="docs/images/model_fit.png" alt="Example SEIR fit to the observed time series" width="100%"><br>
      <sub>Fit to daily counts on days 0–16. Blue circles are observations. Red dashed lines enclose the central 95% prediction interval.</sub>
    </td>
    <td width="50%" align="center">
      <img src="docs/images/forecast.png" alt="Example model forecast with uncertainty intervals" width="100%"><br>
      <sub>Ten-day forecast. The vertical dashed line marks the last calibration day (day 16).</sub>
    </td>
  </tr>
  <tr>
    <td width="50%" align="center">
      <img src="docs/images/parameters.png" alt="Example estimated parameters and interval summaries" width="100%"><br>
      <sub>Bootstrap distribution of β. The red dashed line marks the fit to the observed counts. κ, γ and N are fixed.</sub>
    </td>
    <td width="50%" align="center">
      <img src="docs/images/R0.png" alt="Example bootstrap distribution of the basic reproduction number" width="100%"><br>
      <sub>Bootstrap distribution of the derived reproduction number, R₀ = β/γ, with γ fixed at 1/4.1 per day.</sub>
    </td>
  </tr>
</table>

The [MATLAB gallery scores](docs/images/matlab_gallery_scores.csv) record five forecasts and one fit without forecasting. All six runs used seed 1 and accepted all 300 refits. Each produced 6,000 predictive draws. Each forecast uses ten held-out days to calculate coverage and the mean weighted interval score (WIS).

To reproduce the gallery, save open figures and archive any earlier outputs you want to keep. Both commands close figures and replace matching example results in `output/`. Run either command from the MATLAB code folder.

- [`qdfRunRegressionAndFigures()`](forecasting_odemodels%20code/qdfRunRegressionAndFigures.m) runs the MATLAB regressions first. If they pass, it writes the eleven figures and the score CSV to `output/gallery/` for review.
- [`make_readme_figures(true)`](forecasting_odemodels%20code/make_readme_figures.m) fits the models again, computes the profile likelihood and writes the figures and score CSV directly to `docs/images/`.

<p align="center">
  <img src="docs/images/forecast_by_calibration_length.png" alt="Ten-day SEIR forecasts from the first 14, 17 and 20 observations with 50% and 95% prediction intervals" width="100%"><br>
  <sub>Ten-day forecasts after 14, 17 and 20 observations. Each window has a different set of ten held-out days. Shading shows the 50% and 95% prediction intervals (<a href="#rolling-windows-and-forecast-horizons">forecast evaluation</a>)</sub>
</p>

<p align="center">
  <img src="docs/images/noise_model_comparison.png" alt="The same SEIR forecast under least squares with normal noise, Poisson likelihood and negative-binomial likelihood" width="100%"><br>
  <sub>Three methods fitted to days 0–16 and scored on days 17–26. The 95% prediction intervals contain 2 of 10 counts for least squares with Gaussian noise, 6 of 10 for Poisson, and 8 of 10 for negative binomial (<a href="#estimation-methods-and-observation-models">methods</a>)</sub>
</p>

<table>
  <tr>
    <td width="62%" align="center">
      <img src="docs/images/baseline_comparison.png" alt="SEIR forecast compared with the flat and trend baselines, with weighted interval score by forecast horizon" width="100%"><br>
      <sub>At lead h, each curve shows mean WIS over leads 1 through h. Over ten days, the SEIR-to-baseline WIS ratio is 0.30 for the trend baseline and 0.11 for the flat baseline based on the seven-day mean (<a href="#baselines-and-forecast-ensembles">baselines</a>)</sub>
    </td>
    <td width="38%" align="center">
      <img src="docs/images/profile_likelihood_beta.png" alt="Profile likelihood of the transmission rate with the 95% threshold and interval" width="100%"><br>
      <sub>Profile likelihood of β using the first 17 observations. The shaded area is the approximate 95% likelihood-ratio interval for β (<a href="#profile-likelihood">profile likelihood</a>)</sub>
    </td>
  </tr>
</table>

<details>
<summary>Additional model-state and forecast-performance illustrations</summary>

**Before fitting.** The blue curves use sampled parameter values. The green curve has the smallest sum of squared errors among those draws. The right panel zooms in on the observations. [Model exploration plotter](forecasting_odemodels%20code/plotODEModel.m)

![Example model trajectories before fitting](docs/images/model_solutions.png)

**State trajectories.** The five panels show S, E, I, R and cumulative cases C. The solid line is the bootstrap median and the dashed lines are the 2.5th and 97.5th percentiles of the model states. [Fit plotter](forecasting_odemodels%20code/plotFit_ODEModel.m)

![Example state-variable trajectories and uncertainty summaries](docs/images/stateVars.png)

**Forecast performance.** Scores for the 17-observation quick-start forecast. Each point summarizes leads 1 through h, so the last point of each curve equals row 10 of `performance-forecasting-*.csv`. The 95% prediction intervals cover 8 of 10 days (80%). Mean WIS over the ten days is 48.57. [Forecast plotter](forecasting_odemodels%20code/plotForecast_ODEModel.m)

![Cumulative MAE, MSE, 95% prediction interval coverage and WIS for the 17-observation quick-start forecast](docs/images/forecastingPerformance.png)

</details>

## Validation results

**MATLAB example update.** [GitHub Actions run #13](https://github.com/gchowell/QuantDiffForecast-Toolbox/actions/runs/53203474331) passed on MATLAB R2024a, GNU Octave 7.3 and Python 3.12 for commit `a6906d3`. The separate check of all 22 example presets passed locally in GNU Octave 7.3. The [gallery scores](docs/images/matlab_gallery_scores.csv) come from the MATLAB figure run.

**v2.5.1** passed all three jobs in [GitHub Actions run #9](https://github.com/gchowell/QuantDiffForecast-Toolbox/actions/runs/53146870218) on January 1, 2027. MATLAB R2024a and GNU Octave 7.3 both passed the AICc compatibility check. The full Python 3.12 suite also passed. Local testing covered 204 Python tests and 20 Octave test functions. See the [v2.5.1 validation guide](docs/validation-2.5.1.md) for the AICc compatibility tests and commands.

The following checks passed for **v2.5.0**. The [validation guide](docs/validation-2.5.0.md) includes the commands and numerical results.

| Test suite | Passed | What the tests checked |
| --- | ---: | --- |
| MATLAB revision tests | 4/4 | Free parameter counts, Gaussian bootstrap scale, paired scoring and count validation, including saved forecasts |
| MATLAB regression functions | 14/14 | Bootstrap safeguards, likelihoods, coverage and saved data, including 10/10 forecast-score checks and 10/10 initial-condition checks |
| MATLAB smoke tests | 22/22 | All three suites (8/8, 10/10 and 4/4) passed in 163.97 seconds. They exercised fitting, forecasting, plotting, rolling windows, multiple series, profile likelihood and parameter recovery. |
| [MATLAB 1918 influenza forecast](#check-the-1918-influenza-example) | 300/300 refits | The original fit converged. All refits passed on the first attempt, with zero unresolved and 6,000 verified predictive draws. |
| Python 3.12.16 | 193/193 | Full suite across two runs, including 24 new regression tests |
| GNU Octave 7.3.0 | 19/19 | Test functions covering numerical routines, saved comparisons and influenza forecasts with fixed and estimated initial states |

## Checks and support

| Task or symptom | Command or remedy |
| --- | --- |
| Check all 22 example presets | Run [`qdfTestExampleDefaults()`](forecasting_odemodels%20code/qdfTestExampleDefaults.m) in MATLAB or Octave. From the Python directory, run [`python -m pytest -q tests/test_example_defaults.py`](python/tests/test_example_defaults.py). |
| Check bootstrap retries and exclusions | Run `qdfTestBootstrap1918('controlled')` and `qdfTestBootstrap1918('forecast')`. See the [expected results](#check-the-1918-influenza-example). |
| Check input validation | `qdfSmokeTest([7 8])` checks that unsupported methods and negative count observations are caught. |
| Exercise the main workflows | `qdfSmokeTest()` runs the first eight tests. `qdfSmokeTest2()` adds ten checks, including multiple series and rolling windows. `qdfSmokeTest3(1:3)` covers recovery plotting, a fit with three free model parameters and a profile of κ. `qdfSmokeTest3(4)` fits and plots the bundled Spain under-reporting example using the first 60 observations. |
| Check the observation noise and count likelihoods | Run `qdfTestNoiseAndLikelihood` in the MATLAB code directory (in Octave after `pkg load statistics`). It checks all three negative binomial models against a finite sum, verifies the ordering of high-count rates near the Poisson limit and covers exact zeros in scores and draws. [Noise and likelihood checks](forecasting_odemodels%20code/qdfTestNoiseAndLikelihood.m) |
| Check multiple observed series | Run `qdfTestSeriesIntegrity` for mappings, filenames and detection of mislabeled files. Run `testMultiSeriesExports` in MATLAB for the fitted multi-series workflow. |
| Check the over-dispersion warning of Poisson fits and the default fitting method | Run `qdfTestOverdispersionCheck` in the MATLAB code directory (in Octave after `pkg load statistics`). It checks the threshold, known dispersions, simulated Poisson and negative-binomial counts, and a Poisson fit of the 1918 series. [Over-dispersion checks](forecasting_odemodels%20code/qdfTestOverdispersionCheck.m) |
| Check bootstrap inference for an estimated initial state | From the MATLAB code directory run `qdfTestBootstrapInitial`. In Octave, run `pkg load statistics` first. The check refits the Poisson accumulator, tests all seven observation distributions across two series and estimates coverage at a known mean. |
| Check both initial-state settings on prospective influenza forecasts in Octave | After `pkg load statistics`, run `qdfTestInfluenzaForecastOctave`. It fits 17 observations and checks the next 10 dates using Octave’s LSODE and Nelder–Mead solvers. In MATLAB, `testProspectiveForecastCSV` exercises the native runner and CSV export. |
| Check initial conditions without fitting | `qdfTestInitialConditions()` checks state initialization and objective values against reference values. [Initial-condition checks](forecasting_odemodels%20code/qdfTestInitialConditions.m) |
| Check coverage with missing forecast observations | Run `qdfTestCompleteCoverage` in the MATLAB code directory. [Coverage checks](docs/complete-coverage.md) |
| Check forecast scores without fitting | `qdfTestForecastScores()` checks per-lead and cumulative scores, block totals, baseline ratios and missing targets. [Score checks](forecasting_odemodels%20code/qdfTestForecastScores.m) |
| MATLAB cannot find a function | Run `which Run_Forecasting_ODEModel -all` and `ver` to check the active source folder and installed products. |
| The plotter cannot find a forecast | Use the options and effective window indices, calibration length and horizon from the completed forecast. |
| The options function returns too few outputs | Use a fit-type template for fitting or profiling and a forecast-type template for forecasting or simulation. |

The smoke tests print a verdict for each requested workflow. [First test suite](forecasting_odemodels%20code/qdfSmokeTest.m) · [Second suite](forecasting_odemodels%20code/qdfSmokeTest2.m) · [Third suite](forecasting_odemodels%20code/qdfSmokeTest3.m)

For a software issue, include the command, options file, source revision, MATLAB version, error text and a small shareable dataset. For scientific questions, contact Gerardo Chowell at Georgia State University. [GitHub Issues](https://github.com/gchowell/QuantDiffForecast-Toolbox/issues) · [gchowell@gsu.edu](mailto:gchowell@gsu.edu)

## Citation

Chowell G, Bleichrodt A, Luo R. Parameter estimation and forecasting with quantified uncertainty for ordinary differential equation models using QuantDiffForecast: A MATLAB toolbox and tutorial. *Statistics in Medicine*. 2024, 43(9), 1826–1848. [DOI](https://doi.org/10.1002/sim.10036) · [PubMed](https://pubmed.ncbi.nlm.nih.gov/38378161/) · [Software citation](CITATION.cff)

Report the release you used. Changes in each release are listed in the [changelog](CHANGELOG.md).

<details>
<summary>BibTeX</summary>

```bibtex
@article{Chowell2024QuantDiffForecast,
  author  = {Gerardo Chowell and Amanda Bleichrodt and Ruiyan Luo},
  title   = {Parameter estimation and forecasting with quantified uncertainty
             for ordinary differential equation models using {QuantDiffForecast}:
             A {MATLAB} toolbox and tutorial},
  journal = {Statistics in Medicine},
  year    = {2024},
  volume  = {43},
  number  = {9},
  pages   = {1826--1848},
  doi     = {10.1002/sim.10036}
}
```

</details>

For background on fitting dynamic models and quantifying uncertainty, see [Chowell (2017)](https://doi.org/10.1016/j.idm.2017.08.001).

## License

This toolbox is distributed under CC0 1.0 Universal. [License](LICENSE)
