# Regression checks for QuantDiffForecast 2.5.0

The test cases cover constrained fits, model comparisons when the baseline is unavailable, and validation of observations used with count likelihoods. The [2.4.0 source](https://github.com/gchowell/QuantDiffForecast-Toolbox/tree/fa399c1390ca666f3d6e65b1250dae4dde428cd6) provides the reference implementation.

## What to expect

| Check | Expected result |
| --- | --- |
| Fit the generalized growth model to the first 17 San Francisco influenza observations with the initial count fixed and the exponent constrained to 1 | Both equal bounds and an explicit fixed flag give one free model parameter. With Gaussian errors, the residual variance raises the AICc parameter count to 2. The residual sum of squares is about 903.042, AICc is 114.860 and the bootstrap SD is 7.759. |
| Give a free parameter a starting value at its upper bound | It still counts if its interval has positive width. |
| Compare four targets after ten daily observations using a seven-day flat baseline | The history supplies three one-step errors. The baseline needs five. Keep all four model targets and report zero baseline pairs. Leave relative WIS undefined. |
| Combine two windows with known draws, only one with a usable baseline | The saved comparison fixture gives mean WIS 5 over eight model targets and paired WIS 2 over four targets. Compute relative WIS from the four paired scores. |
| Supply fractional observations that add up to an integer | Reject them before aggregation for methods 1, 3, 4 and 5. Retain nonnegative fractional fitted means and fixed starting states. Keep pending targets as NaN. |
| Score a series with a missing intermediate target | Retain later observed lead scores. Keep whole-horizon coverage undefined until all outcomes are available. |

### Reusing existing forecasts

Regenerate any fit or forecast that specified identical lower and upper bounds for a parameter with its fixed flag set to zero. This changes the estimated residual scale for Gaussian bootstrap sampling, so rescoring the old draws alone cannot repair the intervals. Save the old files separately. With valid, unaffected 2.4.0 members, run the comparison again on the existing draws to obtain updated summaries.

In a Python migration test, the reader detected the affected 2.4.0 model. The refitted AICc changed from 117.937 to 114.860 with unchanged residual sum of squares. An unaffected short-window Poisson forecast retained MAE 31.50 and WIS 26.0974 with the flat baseline enabled. The short test uses three bootstrap datasets for regression testing only. It cannot establish forecast skill or interval calibration.

## Python

From the repository root, run the following in a Python environment with the test dependencies installed.

```bash
cd python
python -m pip install -e ".[test]"
python -m pytest -q
```

For a focused rerun, use the three files below from the same directory.

```bash
python -m pytest -q tests/test_free_model_parameters.py tests/test_comparison_masks.py tests/test_count_validation.py
```

## MATLAB and GNU Octave

From the repository root, select the code folder. Keep other forecasting toolboxes off the path because some helper names overlap.

```matlab
cd('forecasting_odemodels code')
qdfTestFreeModelParams
qdfTestComparisonMasks
qdfTestCountValidation
qdfTestSavedComparison
```

The first three checks use numerical functions available in standard GNU Octave. The fourth requires table support. In Octave, load Tablicious for the table checks and the statistics package for distribution functions. The extended checks below exercise the existing fit, bootstrap, scoring and saved-data paths.

```matlab
qdfTestBootstrap1918('controlled')
qdfTestBootstrapInitial
qdfTestNoiseAndLikelihood
qdfTestOverdispersionCheck
qdfTestConditioningAndReuse
qdfTestCompleteCoverage
scores = qdfTestForecastScores();
assert(all(strcmp(scores(:,2),'PASS')))
initial = qdfTestInitialConditions();
assert(all(strcmp(initial(:,2),'PASS')))
qdfTestSeriesIntegrity
testAICcLabels
testBenchmarkPointScores
testEnsembleWeightRules
testIssuedWIS
testPointForecastMedians
if exist('OCTAVE_VERSION','builtin')
    qdfTestInfluenzaForecastOctave
end
```

## MATLAB smoke tests

Run these three suites from the MATLAB code folder with the [required toolboxes](../README.md#requirements-and-installation) installed.

```matlab
rng(1,'twister')
R1 = qdfSmokeTest();
R2 = qdfSmokeTest2();
R3 = qdfSmokeTest3();
R = [R1; R2; R3];
assert(size(R,1) == 22 && all(strcmp(R(:,2),'PASS')))
```

## Results for v2.5.0

### MATLAB

All four revision tests passed.

| Test | Observed result |
| --- | --- |
| `qdfTestFreeModelParams` | Equal bounds and an explicit fixed flag both gave *k* = 2, AICc = 114.85999 and a Gaussian bootstrap standard deviation of 7.75904. |
| `qdfTestComparisonMasks` | The model retained valid scores when the baseline was unavailable. Relative WIS was undefined with no paired targets or zero mean baseline WIS. |
| `qdfTestCountValidation` | Methods 1, 3, 4 and 5 rejected invalid counts. Methods 0 and 6 accepted continuous observations. |
| `qdfTestSavedComparison` | The short window retained four model targets and zero pairs. Across two windows, mean WIS was 5 over eight model targets and 2 over the four paired targets. Only the four pairs contributed to relative WIS. |

All 14 regression functions passed, including all 10 forecast-score checks and all 10 initial-condition checks. The controlled bootstrap test deliberately triggered `PASS`, `PASS WITH WARNING`, `REVIEW` and `FAIL`. The last case accepted 18 of 20 refits and correctly released zero draws.

The three smoke suites passed 8/8, 10/10 and 4/4 tests in 163.97 seconds overall. The weakly identified SEIR example and the Spain COVID-19 example each had zero unresolved refits out of 20. The profile for κ in the weakly identified model reached the search bound. This illustrates why a successful fit alone cannot establish parameter identifiability.

### 1918 influenza forecast in MATLAB

The [forecast check](../README.md#check-the-1918-influenza-example) fit the SEIR model to the first 17 daily observations from San Francisco and forecast the next 10 days. It used the negative-binomial likelihood (method 3), a fixed first observation and seed 1. This run used 300 bootstrap datasets, separate from the Poisson simulation in `qdfTestBootstrapInitial`.

| Diagnostic | Observed result |
| --- | --- |
| Window status | `PASS` |
| Original fit | Converged with β = 0.7721 and α = 1.693 |
| Accepted on the first attempt | 300/300 (100%) |
| Retried / recovered / unresolved | 0 / 0 / 0 |
| Model trajectories | 27 × 300 |
| Predictive draws | 27 × 6,000 (20 draws per accepted refit) |
| Elapsed time | 0.62 minutes on the test machine |

The check verified the dimensions and finiteness of both arrays, agreement between the returned and saved predictive draws, and a fixed first observation of four in every draw. To repeat the check, save any open figures first. The runner closes them and replaces earlier outputs for the model name `SEIR-1918-QC`.

```matlab
S = qdfTestBootstrap1918('forecast');
disp(struct2table(S,'AsArray',true))
assert(strcmp(S.status,'PASS') && S.originalConverged)
assert(S.requested == 300 && S.accepted == 300)
assert(S.unresolved == 0 && S.predictiveDraws == 6000)
```

A refit recovered on retry still counts toward acceptance. The number of retries can vary across systems.

### Python and GNU Octave

- Python 3.12.16 with NumPy 2.3.5, SciPy 1.17.0 and pandas 2.2.3. All 193 Python tests passed across two runs, including 24 new regression tests. The suite includes fitting, forecasting, bootstrap refits, model comparison, ensembles, profile likelihood and parameter recovery.
- GNU Octave 7.3.0 with Statistics 1.5.3 and Tablicious 0.4.7. All 19 test functions in the [shared checks](#matlab-and-gnu-octave) passed. The influenza forecast check completed 16 refits for each initial-state setting and matched all ten forecast dates in each run.
- The Octave influenza check uses its own numerical solver and optimizer with toolbox likelihood and sampling functions. The MATLAB smoke tests exercised the native fitting and forecasting runners separately.
