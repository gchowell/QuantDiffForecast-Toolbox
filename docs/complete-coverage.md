# Prediction interval coverage in QuantDiffForecast v2.1.1

## When to report coverage

Report coverage through lead *h* only when all observations from 1 through *h* are available. Missing outcomes leave cumulative coverage undefined from the first gap onward. A later observed lead still receives its own score.

Use consecutive time rows with an increment of one. Keep an unavailable held-out value as `NaN`. A zero counts as an observation. A realized value exactly on either interval endpoint counts as covered. Scoring rejects a skipped, duplicated or out-of-order target timestamp so that later values cannot shift to earlier leads.

For the full runners with `getperformance = 1`, include one time row for every requested target. Calibration rows should be complete. For an entirely prospective forecast, keep using `getperformance = 0`. The standalone scoring functions also accept observations ending before the forecast horizon. They return scores for complete earlier leads and mark pending scores as missing.

## Replaying a three-day forecast

A 17-day exponential fit to the bundled San Francisco influenza series supplied 320 predictive draws per target. The following example deliberately withholds the second outcome. Both available outcomes are inside their intervals.

| Lead | Outcome | 95% interval | At this lead | Through this lead, previous | Through this lead, revised |
| --- | ---: | --- | ---: | ---: | ---: |
| 1 | 108 | [88, 132] | 100% | 100% | 100% |
| 2 | Missing | [114, 171] | Missing | 50% | Missing |
| 3 | 188 | [154.5, 221] | 100% | 66.67% | Missing |

The earlier main performance file treated a missing outcome as a miss. The revised main file agrees with the detailed file. With the same draws, supplying 141 for lead 2 produces 100% coverage through lead 3. Supplying 200 produces 66.67%. These are controlled checks of the calculation. Three days cannot establish the calibration of a nominal 95% interval.

## Reading the results

- In `performance-forecasting-*.csv`, the column `Coverage 95%PI` reports cumulative coverage for single models and ensembles.
- In `scores-byhorizon-*.csv`, `coverage95_pct_at_lead` evaluates one target and `coverage95_pct_through_lead` evaluates all targets through it. A missing score may appear as a blank CSV field or `NaN`.
- Single-forecast and comparison summary coverage requires complete observations across the requested targets. The number of scorable targets and the loss summaries retain their existing definitions. A comparison by individual lead still uses shared observations for that lead.
- For aggregated forecasts, a block needs every observation in that block. Only complete blocks of the requested size enter the analysis.
- Regenerate scores for affected windows. Complete, aligned windows need no change. To rescore saved draws without fitting, use `quantdiffForecastScores` in MATLAB or `forecast_scores` in Python with matching observations. If the source data have changed, regenerate member files before running a comparison or ensemble that checks the original data.

## Validation on 2026-12-14

The baseline was [commit 73be1ef](https://github.com/gchowell/QuantDiffForecast-Toolbox/commit/73be1ef2bae85442153ac99069c1650b47373e58).

- Python 3.12.16 with NumPy 2.3.5, SciPy 1.17.0 and pandas 2.2.3 passed 106 tests, including 17 new checks. The new tests cover all eight missingness patterns for three leads, truncated series, nonfinite values, aggregate blocks, missing interval limits, skipped timestamps and saved model, comparison and ensemble results.
- In 160 additional complete-data cases the original and revised Python scorers agreed exactly on the main, detailed, quantile and weighted interval scores. The cases used four calibration lengths, four horizons and ten draw matrices per combination.
- GNU Octave 7.3.0 with Statistics 1.5.3 and Tablicious revision `979a496` passed 11 test functions. These included the new coverage checks, ten existing forecast-score checks, a comparison with a shared gap, exact pooled quantiles, and influenza forecasts with fixed and estimated initial conditions. Python and Octave reproduced all three outcomes of the replay above.
- The native MATLAB run passed the complete-horizon regression and all ten forecast-score checks. With all ten observations available, the two comparison fixtures had 95% coverage of 100% and 0%. With one observation withheld, both summary coverage values became `NaN` and `nTargets` fell to nine. The conditional influenza fit returned beta 0.772099, alpha 1.693021 and objective -845.436328.
- In that MATLAB run, incomplete test files triggered warnings when `load` requested absent variables. The revised loader checks the file contents first. The expanded reuse test verifies that missing optional draws are allowed, missing required ensemble fields raise `run_ensemble:vars`, and conflicting or unverified files still raise the appropriate errors. The revised reuse test passed without warnings in GNU Octave. After the loader change, both `qdfTestCompleteCoverage` and `qdfTestConditioningAndReuse` passed in native MATLAB without warnings. In the ten-target comparison, withholding one outcome again made both 50% and 95% summary coverage unavailable, while MAE, RMSE and WIS still used the nine shared targets. Baseline scores were unavailable because this comparison used `Baseline = none`.
- Python exercised the full forecast and ensemble runners. The MATLAB and Octave checks covered scoring and validation of saved inputs. These checks do not establish a native MATLAB run of the entire graphical workflow.

## Run the checks

From `forecasting_odemodels code` in MATLAB, run the following commands. In Octave, load Statistics and a compatible table package first.

```matlab
qdfTestCompleteCoverage
results = qdfTestForecastScores();
assert(all(strcmp(results(:,2),'PASS')))
qdfTestConditioningAndReuse
```

From the `python` folder, run the focused checks or the full suite.

```bash
python -m pytest -q tests/test_complete_coverage.py
python -m pytest -q
```
