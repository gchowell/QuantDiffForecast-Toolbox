# Changelog

Versions follow the tags of this repository. Entries list what changed for a user of the toolbox.

One version number covers the MATLAB toolbox and the Python package. It is recorded in [`CITATION.cff`](CITATION.cff), `python/pyproject.toml` and `quantdiffforecast.__version__`. Any change that can alter fitted numbers, intervals or scores gets a new version.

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
