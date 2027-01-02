# Changelog

Versions follow the tags of this repository. Entries list what changed for a user of the toolbox.

One version number covers the MATLAB toolbox and the Python package. It is recorded in [`CITATION.cff`](CITATION.cff), `python/pyproject.toml` and `quantdiffforecast.__version__`. Any change that can alter fitted numbers, intervals or scores gets a new version.

## v2.5.2 (unreleased)

### Fixed

- MATLAB and Python use 6,000 draws by default for the simulated trend and legacy flat baselines. Set `BaselineDraws` or `baseline_draws` to override this count. Odd counts round up to even. The empirical flat baseline keeps 200 draws. Member order and the figure sample size no longer set the baseline sample size.
- Predictive quantiles, including the issued median, use the inverse empirical CDF for individual models, baselines and linear pools. Each member retains its full weight regardless of its number of draws. Parameter and latent-state intervals are unchanged.
- Both ensemble runners recompute calibration WIS from saved predictive draws before assigning weights. Rerun comparisons and ensembles to refresh previously exported results. Compatible saved draws can be reused.

### Testing

- Added regression tests for order and plot sample size, tied quantile boundaries, identical predictive distributions, zero weights, unequal draw counts and previously saved calibration scores.

## v2.5.1 (2027-01-01)

### Fixed

- MATLAB and Python now check that Akaike ensemble weights compare the same calibration times, all response columns in the same order, and the same treatment of the initial observations. The saved calibration slice and AICc origin must match the requested window.
- The ensemble runner rejects comparisons between count probability masses and continuous densities. It uses the fitting method, including Gaussian least squares for method 0, independently of the bootstrap noise.
- These checks apply to `akaike`, `1` and legacy `0`. Compatible weights and the equal and WIS rules keep their existing formulas.

### Testing

- Added [AICc integration checks](docs/validation-2.5.1.md) to the regression workflow. With plots disabled, the ensemble runner skips drawing figure trajectories and retains the baseline draw count. Octave can export the ensemble's numeric tables with Tablicious.

### Upgrading

Rebuild earlier Akaike ensembles with `run_ensemble`. Compatible saved member forecasts from v2.5.0 can be reused. For rejected comparisons, refit the members on a common basis or explicitly choose equal weights when the forecast target is shared.

## v2.5.0 (2026-12-31)

### Fixed

- The fitting, forecasting and profile runners now count a model parameter only when its fixed flag is off and its upper bound exceeds its lower bound. Equal bounds and an explicit fixed flag give the same AICc and residual degrees of freedom. The correction also affects dispersion estimates and bootstrap uncertainty. An estimated parameter that reaches a bound still counts.
- A missing baseline interval no longer drops valid absolute model scores. Comparison summaries report the model and paired sample sizes separately. Relative WIS divides the mean model WIS on paired targets by the mean baseline WIS on those same targets. It is undefined without pairs or when the mean baseline WIS is zero.
- Poisson and negative-binomial fits require finite nonnegative integers on informative calibration rows and known forecast targets. A fixed first state may be fractional. Pending targets may be NaN. Least squares and absolute-deviation fits retain continuous observations.

### Upgrading

- Refit models with equal bounds on parameters marked free, including their bootstrap runs. Regenerate affected forecasts before comparisons or ensembling. The readers detect the old counting convention for these configurations. Other valid v2.4.0 forecasts retain their existing configuration format.
- Regenerate comparison summaries from saved forecasts to get the new counts and paired scores. Review any rejected observations against the source data. The toolbox leaves those observations unchanged.
- The initial-state bounds, bootstrap retry schedule and acceptance thresholds remain unchanged.

### Validation

- MATLAB passed all 4 revision tests and 14 regression functions, including 10/10 forecast-score checks and 10/10 initial-condition checks. The controlled bootstrap test produced all four expected outcomes, including zero released draws for a failed window.
- All 22 MATLAB smoke tests passed (8/8, 10/10 and 4/4) in 163.97 seconds. The weakly identified SEIR model and the Spain COVID-19 example each completed 20 of 20 bootstrap refits.
- The [1918 influenza forecast](README.md#check-the-1918-influenza-example) passed in MATLAB. The original fit converged (β = 0.7721, α = 1.693). All 300 refits passed on the first attempt, with zero unresolved. The check verified 300 model trajectories and 6,000 predictive draws over 27 days.
- Python passed 193/193 tests, including 24 new regression tests. GNU Octave passed 19/19 test functions. See the [validation guide](docs/validation-2.5.0.md) for commands and numerical results.

## v2.4.0 (2026-12-29)

MATLAB and Python now exclude unresolved bootstrap fits from inference. Rerunning an analysis can change estimates, intervals and forecast scores.

### Upgrading

- Archive existing results and regenerate fits and forecasts before reusing them. Saved forecasts now use configuration version 3. Comparisons and ensembles require a valid bootstrap audit and matching inputs.
- When a saved rerun fails the bootstrap checks, a failure record blocks reuse of the earlier forecast. A successful rerun clears the record. Regenerate older parameter recovery replicates to include them in new summaries.

### Changed

- The runners check that the optimizer converged at the returned parameters, the objective is finite, the parameters are within bounds and the trajectories are complete and finite. A replacement solution after rescaling or polishing must establish its own convergence. An unresolved original fit stops inference for that window.
- Bootstrap retries use the same simulated observations. The starting-point budget increases from 1 to 5 to 10, with higher solver limits on the final attempt. Valid predictive draws are required for acceptance.
- Parameter intervals, derived quantities, Monte Carlo errors, bound-hit fractions, forecasts and scores use only accepted refits. Each accepted refit contributes 20 predictive draws for a released window.
- Parameter recovery studies continue after a failed bootstrap replicate. Summaries exclude failed or unverified replicates and report how many included replicates received a warning or require review.

### Added

- [Per-window bootstrap status](README.md#bootstrap-safeguards) in `bootstrap-diagnostics-*.csv`, with retry and recovery counts, the accepted fraction and the number of predictive draws. MATLAB saves the attempt history in `numericalAudit`. Python exposes `res.bootstrap_diagnostics` and the `bootstrap_audit` for each window.
- With the default settings, full acceptance gives `PASS`. Acceptance from 99% to below 100% gives `PASS WITH WARNING`. From 95% to below 99%, `REVIEW` marks provisional results. Below 95%, `FAIL` withholds inference. Configure these thresholds with `params.bootstrapMinAcceptance` and `params.bootstrapReviewThreshold`.
- [Two MATLAB checks for the 1918 influenza example](README.md#check-the-1918-influenza-example). The controlled check exercises all four outcomes. The native forecast check accepted 300 of 300 datasets and verified 6,000 predictive draws.

## v2.3.1 (2026-12-22)

- MATLAB and Python now evaluate negative binomial methods 3 and 4 with the stable method 5 formula, fixing the variance exponent at 1 and 2 respectively. The parameter counts and dispersion bounds are unchanged. Refitting can materially change estimates and profile intervals near the Poisson limit.
- Exact zeros are retained in least squares and absolute deviations. After conditioning, a zero count mean contributes zero loss for a zero observation and infinite loss for a positive observation. All count samplers return zero at a zero mean.
- Each observed series must map to a distinct state. Multi-series outputs identify the series position, state and level or increment flag. Comparisons and ensembles verify the saved series before reuse. Single-series filenames are unchanged.
- Recreate forecasts in a clean output folder before comparing models or pooling forecasts. The saved forecast configuration now uses version 2. Older forecasts cannot be reused by these workflows.
- Regression tests cover large counts at low dispersion, zero means, invalid mappings, distinct exports and detection of swapped series.

## v2.3.0 (2026-12-18)

The default fit no longer assumes Poisson noise, and a Poisson fit of over-dispersed counts now says so.

### Rerun

- **Fits obtained with the default fitting options**, that is `Run_Fit_ODEModel` or `Run_ProfileLikelihood_ODEModel` called without an options function, `@options_fit` in MATLAB and `options_fit()` in Python. They used Poisson likelihood and now use the negative-binomial likelihood of method 3. The estimate of β changes little; the intervals widen. Analyses that pass their own options function, and every forecast, are not affected.
- Nothing else. The new warning changes no fitted number, interval or score: a seeded Poisson run gives the same numbers as before.

### Fixed

- **Console output of the three runners** (`Run_Fit_ODEModel.m`, `Run_Forecasting_ODEModel.m`, `Run_Forecasting_ODEModel2.m`). Statements without a closing semicolon no longer display their values: `numparams`, `nEffWindow`, the outputs of `getAICc`, `WISC_model1` and `WISFS_model1`, `composite12`, the `line1` plot handles, and two `size(...)` calls left from debugging. The progress messages that were bare strings, shown as `ans = 'bootstrapping..'`, are printed with `fprintf` and name the window (`Bootstrapping for tstart = 1`, `Bootstrapping completed for tstart = 1`). Two messages now carry the numbers that were displayed before them: the warning for a first observation of zero names the window, and the error for a series too short for the forecasting period gives the observations available and needed. No computed value changes. `plotFit_ODEModel.m` and `plotForecast_ODEModel.m` still display some values.

### Changed

- **`options_fit.m` and `options_fit()` use `method1 = 3`** (negative binomial, variance μ + αμ), the method of `options_forecast.m`. They used `method1 = 1`. On the first 17 observations of the 1918 influenza series the Poisson fit leaves a Pearson dispersion of 6.0, far above the 2.04 expected at most for Poisson data, so its bootstrap intervals are too narrow. With 300 bootstrap datasets (Python package, seed 1) the estimate of β is 0.7718 (95% interval 0.753 to 0.790) under the Poisson likelihood and 0.7721 (0.744 to 0.803) under method 3. In a simulation with that variance (SEIR model, β estimated, 20 calibration days, 60 datasets, Python package) the 95% interval of β covered the true value in 60% of the datasets under the Poisson likelihood and in 93% under method 3.

### Added

- **Warning `QuantDiffForecast:overdispersion`** after every fit with `method1 = 1`, in `Run_Fit_ODEModel.m`, `Run_Forecasting_ODEModel.m`, `Run_Forecasting_ODEModel2.m` and the Python runners. [`quantdiffCheckOverdispersion.m`](forecasting_odemodels%20code/quantdiffCheckOverdispersion.m) (`check_overdispersion` in Python) computes the Pearson dispersion of the data around the fitted curve with `estimatePearsonDispersion.m` and warns when it exceeds the 99th percentile expected for Poisson data, `chi2inv(0.99, dof)/dof` with `dof` the usable points minus the estimated curve quantities (1.93 for 18, 1.52 for 50). The quantile comes from `gammaincinv`, so no toolbox is needed. On simulated Poisson data the warning appears in 1.1% to 1.3% of fits, also at low counts; with 17 observations it detects a variance of six times the mean in 99% of fits, three times in about 80% and twice in about 40%, so its absence does not show that a Poisson model is adequate. The message gives the dispersion, the number of points, the threshold and the square root of the dispersion, the factor by which the intervals are too narrow when the variance is that multiple of the mean. A large dispersion can also come from a curve that does not follow the data.
- **Checks:** `qdfTestOverdispersionCheck.m`, a plain function for MATLAB and GNU Octave, and `python/tests/test_overdispersion_check.py` with the same numbers. Both include a Poisson fit of the 1918 series (β = 0.7718, dispersion 6.01), which the Octave check obtains with `ode45` and `fminsearch` and the Python check with the package runner.

## v2.2.0 (2026-12-14)

This release closes the four remaining differences from GrowthPredict (v1.2.1) that sat in this toolbox: the solver tolerances of the Python package, the search-scale default, the guards of the observation noise and the evaluation of the method 5 likelihood.

### Rerun

- **Python results.** The Python package solves the ODE at tighter tolerances, so objective values, AICc and estimates change in about the fifth or sixth digit, and bootstrap intervals and scores within Monte Carlo error. On the 17-observation 1918 influenza forecasts (least squares, Poisson and negative binomial, seed 1, B = 60) the estimate of beta changed by at most 0.0015% and AICc by at most 0.00005. Saved Python forecasts carry the former solver profile: comparisons and ensembles ask for them to be regenerated. MATLAB results are not affected by this item.
- **Fits with `method1 = 5`** in MATLAB and Python. The likelihood is evaluated differently. Estimates of a well-determined fit move at the precision of the optimizer (2e-5 in the example above); intervals of a weakly determined `alpha` or `d`, and any fit with `alpha` near its lower bound, can change more.
- **Your own options files without `params.logscale`.** They now search on the log scale. Add `params.logscale = false;` to keep the former linear search. Every shipped options file sets the field, apart from `options_fit_SEIR_flu1918_PL_C.m`, which is used with the profile-likelihood runner and that runner sets the scale itself.
- Nothing else. For methods 0, 1, 3, 4 and 6 a seeded MATLAB run gives the same numbers as before.

### Fixed

- **Method 5 likelihood** (`quantdiffObjectiveValue.m`, `objective_value` in Python). The negative-binomial term `gammaln(y+m) - gammaln(m)` subtracts two nearly equal numbers when the size `m = mu^(2-d)/alpha` is large, that is when `alpha` is small: the objective was off by about 1e-4 at `alpha = 1e-4`, 1e-2 at `alpha = 1e-6` and 1 at the lower bound `alpha = 1e-8` for counts in the tens of thousands, against a likelihood-ratio threshold of 1.92. For a size above 1e4 the term is now taken from Stirling's series, which has no such difference, and the logarithms of small odds use `log1p`. The error is below 1e-9 over the whole range, down to the Poisson limit. Methods 3 and 4 share the subtraction but with a smaller size: for method 3 the error is about 2e-4 at `alpha = 1e-6` and reaches 1e-2 only at the lower bound with counts in the tens of thousands, and for method 4 it stays below 2e-6; they are unchanged.
- **Observation noise without over-dispersion** (`AddErrorStructure.m`, `add_error_structure`). A negative binomial whose variance does not exceed its mean was drawn with an infinite or negative size parameter and gave `NaN`: `dist1 = 2` with a factor of 1 or less, and methods 3 to 5 when `alpha*mean^(d-1)` is below rounding error. Those draws are now Poisson, the limit. Non-finite draws stop with `QuantDiffForecast:AddErrorStructure:InvalidDraws`, and an unsupported `dist1` with `QuantDiffForecast:AddErrorStructure:UnsupportedDist` (it returned zeros). The random numbers of every other case are unchanged, so seeded runs reproduce.

### Changed

- **`params.logscale` defaults to `true`** when the field is omitted or empty, in `fit_model.m` and in `Params` of the Python package. It was `false`.
- **Python ODE tolerances**: RelTol 1e-8 and AbsTol 1e-10 (were 1e-6 and 1e-8), the values of the Python port of GrowthPredict; the solver profile is `quantdiff-consistent-v2`. With LSODA the former values left the objective off by 3e-6 on the bundled SEIR example and by 8e-5 on a generalized logistic fit that GrowthPredict reproduces to 6e-8 at the new values. `quantdiffODEOptions.m` is unchanged: the evidence is for the SciPy solver only.

### Added

- **Checks:** `qdfTestNoiseAndLikelihood.m`, a plain function for MATLAB and GNU Octave, and `python/tests/test_noise_and_likelihood.py` with the same numbers.

## v2.1.1 (2026-12-14)

### Rerun

Regenerate single-model, comparison and ensemble score tables for forecast windows containing missing outcomes. Complete, correctly aligned windows need no rerun. This change affects scoring only. See the [coverage checks](docs/complete-coverage.md).

### Fixed

- The MATLAB forecast loader now requests only fields listed in the MAT file. Missing optional fields no longer trigger individual load warnings. The comparison and ensemble functions still reject missing required fields and mismatched input data.
- Coverage through lead *h* now requires all outcomes through that lead. A missing outcome leaves subsequent cumulative percentages unavailable while later observed targets retain their individual scores. The MATLAB and Python scorers apply this rule to single models, ensemble members and pooled quantiles.
- Comparisons and ensembles accept identical missing values at the same positions. The scorers reject skipped target times and preserve complete earlier leads when a series ends early. Full-horizon coverage is missing when an outcome is pending.
- **`testPointForecastMedians.m`** stopped with `Invalid syntax for calling function 'mae'` on installations with the Deep Learning Toolbox. Its `mse` and `mae` variables were created inside an `evalc` string, so MATLAB read `mae(:,2)` as a call to the toolbox function of that name. The test now calls the scoring function directly with distinct variable names. This test and `qdfTestForecastScores` also avoid multi-output `evalc`, which failed in Octave.

### Changed

- **Python example** `options_fit_SEIR_unreported_covid_spain_dist1_1` uses the model name of the MATLAB option set (`SEIR covid with underreporting`), so its output file names match MATLAB's. Files written earlier by this example carry the old name (`SEIR covid model with underreporting`).
- **`make_readme_figures`** saves all eleven README figures. It adds a fit without forecasting and saves the displays of `plotFit_ODEModel`, `plotForecast_ODEModel` and `plotODEModel` next to the four comparison figures, then lists the files it updated.

### Documentation

- The README example figures were regenerated with conditional fitting, and their captions updated: the 17-observation negative-binomial forecast covers 8 of 10 held-out counts (7 in release 2.0.0), and the WIS ratio to the trend baseline is 0.29 (0.30).
- The README lists the parameter-histogram CSV among the outputs and places the AICc notes after the outputs table.
- `python/README.md`: current test, file and line counts; `baseline_window=7` in the own-model example; the full list of option sets that are not ported; the one CSV name that differs from MATLAB.
- Comments in the options files list method 6 and describe the `dist1 = 2` variance factor as estimated from the Pearson residuals of the fit.

## v2.1.0 (2026-12-10)

### Rerun

- Fixed first observations initialize each fitted series and are excluded from its fitting objective, bootstrap refit objective, profile likelihood and AICc. Estimated initial states use every observation. Regenerate fixed-initial-state fits and intervals for the revised likelihood.
- Model comparisons and ensembles verify the fitting settings and numeric input before accepting a saved member. Conflicting configurations sharing a filename produce an error. Assign distinct internal model names and regenerate older member forecasts to compare them.
- Run `python -m pytest -q` from `python/`. In the documented MATLAB directory, run `qdfTestConditioningAndReuse`. In GNU Octave load the statistics and datatypes packages first. The regression fits the production objective with `fminsearch` and checks comparison scores with known draws.

### Added

- **Python package** (`python/`, `quantdiffforecast`), a port of the MATLAB toolbox. It was numbered 0.1.1 (2026-11-27) and 0.1.2 (2026-12-09); from this release it takes the toolbox version.
- **Point-forecast benchmark** across toolboxes (`benchmarkPointScores.m`, `docs/point-benchmark`).
- **Named ensemble weight rules** (`ensembleWeightRule.m`, `relativeWisWeights.m`): equal, Akaike, inverse calibration WIS and softmax calibration WIS. The weights used by a pool are written to a file (`writeEnsembleWeights.m`).
- **WIS from the 23 issued quantiles** (`wisFromQuantiles.m`).
- **AICc table** with likelihood and penalty columns (`quantdiffAICcTable.m`).
- **Checks:** `qdfTestConditioningAndReuse`, `qdfTestBootstrapInitial`, `qdfTestInfluenzaForecastOctave`, `testAICcLabels`, `testBenchmarkPointScores`, `testEnsembleWeightRules`, `testIssuedWIS`, `testPointForecastMedians` and `testProspectiveForecastCSV`.

### Fixed

- The Python package imports with joblib 1.6 and later. It imported `joblib.externals.cloudpickle`, which those releases no longer include.
- `plotForecast_ODEModel` keeps `model_median`, `predictive_median` and the point-forecast columns when it rewrites `Forecast-*.csv`. In v2.0.0 it wrote five columns.

### Removed

- The standalone Windows and Mac packages (`stand alone executable`).

## v2.0.0 (2026-11-26)

The first tagged release. The 2024 tutorial paper and video describe the original workflow, which had no version number. This entry summarizes what the repository has gained since the paper; for individual changes, see the commit history.

### Rerun

- **Results obtained by calling a runner without arguments.** The default options changed. `options_fit.m` now fits the 1918 San Francisco influenza series by Poisson likelihood with 300 bootstrap datasets; at the time of the paper it used least squares, 40 bootstrap datasets and a different data file. Analyses that pass their own options function are not affected by this change.
- **Results from earlier revisions in general** can differ, because fitting, bootstrap and scoring code changed between the paper and this release. Record the release you use.

### Added

- **Profile likelihood** (`Run_ProfileLikelihood_ODEModel.m`, `plot_PL_1918_examples.m`).
- **Practical identifiability simulations** (`Run_PracticalIdentifiability_ODEModel.m`, `plotPracticalIdentifiabilityResults.m`, `summarizeIdentifiability.m`), with identifiability indices and bound-hit fractions (`quantdiffPII.m`, `boundHitFractions.m`).
- **Forecast scores for each lead and comparison of models across forecast origins** (`quantdiffForecastScores.m`, `quantdiffCompareForecasts.m`), with flat and trend baselines (`baselineForecast.m`).
- **Forecast ensembles** (`run_ensemble.m`, `getensemble_linearpool_from_curves.m`, `ensembleWeights.m`).
- **Initial conditions for each rolling window** through `vars.initialFcn` (`quantdiffInitialConditions.m`).
- **Estimation method 6,** the sum of absolute deviations with Laplace noise (`estimateLaplaceScale.m`), and a Pearson estimate of the variance-to-mean factor for least squares with negative-binomial noise (`estimatePearsonDispersion.m`).
- **SEIR model with an unreported infectious compartment** and the Spain COVID-19 example (`SEIR_unreported.m`, `R0s_unreported.m`, `input/curve-cases-covid-spain.txt`).
- **Checks** that run without the test framework: `qdfSmokeTest`, `qdfSmokeTest2`, `qdfSmokeTest3`, `qdfTestInitialConditions` and `qdfTestForecastScores`.
- **`make_readme_figures.m`** regenerates four of the README figures.
- **`CITATION.cff` and this changelog.**

### Removed

- `composite1.m`, `SIR1.m`, `R0s_SIR.m` and `getMeanVarianceRatio.m`, which no runner or example used.
- `input/curve-pandemic influenza-SF 1918.txt`. The 1918 series is `input/curve-flu1918SF.txt`.
- `Run_PracticalIndentifiability_ODEModel.m` (misspelled name). Use `Run_PracticalIdentifiability_ODEModel.m`.

### Known limits

- **The standalone Windows and Mac packages** in `stand alone executable` were last updated in April–May 2025 and do not include later changes to the MATLAB source.
- **`plotForecast_ODEModel` rewrites `Forecast-*.csv`** with five columns, dropping `model_median`. Read the file before plotting if you need that column. Fixed in v2.1.0.
- **`Run_Forecasting_ODEModel2.m`** is a variant of the forecast runner used by the practical-identifiability study. A change to one runner does not carry over to the other.

## Before v2.0.0

See the commit history.
