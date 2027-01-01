# Checking Akaike ensemble weights in v2.5.1

## What changed

A model can forecast the requested series while fitting extra series or using a different set of observations. That changes the likelihood behind its AICc. The ensemble runner now checks the basis of comparison before calculating Akaike weights. It applies the same policy to `0`, `1` and `akaike`. It never substitutes another weighting rule.

| Inputs | Expected result |
| --- | --- |
| Same observed counts, Poisson and negative binomial fits | Accept |
| Same observations, Gaussian and Laplace fits | Accept |
| Same observations, different internal state numbering | Accept |
| Same forecast series, fixed and estimated first observation | Reject |
| Extra or changed response in the joint calibration data | Reject |
| Different calibration times or saved window origin | Reject |
| Count likelihood and Gaussian fit with Poisson bootstrap noise | Reject |
| Different held-out observations only in an unselected response | Accept |
| Explicit equal weights for two members forecasting the same series with different `fixI0` | Assign 0.5 to each |

The checks use numeric data in column order. The analyst must verify that columns represent the same quantities and units. AICc still measures fit across **all** responses. A valid comparison of joint likelihoods need not yield the best forecast for a single response.

## Run the focused tests

From the repository root, install the Python package with its test dependencies, then run the integration tests.

```bash
cd python
python -m pip install -e '.[test]'
python -m pytest -q tests/test_aicc_compatibility.py
```

The Python tests fit small ODE models and read their saved forecasts. Use `python -m pytest -q` in the same directory for the full suite.

In MATLAB, start at the repository root.

```matlab
cd('forecasting_odemodels code')
qdfTestAICcCompatibility()
```

In GNU Octave, install the Statistics package and Tablicious 0.4.7 first. From the repository root, run the following if both are installed as Octave packages.

```bash
cd 'forecasting_odemodels code'
octave-cli --quiet --no-init-file --no-history --eval "pkg load statistics; pkg load tablicious; qdfTestAICcCompatibility();"
```

The [GitHub workflow](../.github/workflows/quantdiffforecast-regression.yml) also supports loading the extracted Tablicious `inst` directory directly. It lists the full shared regression suite. The Octave test uses controlled saved forecasts with bootstrap audits, four held-out days and plots disabled. It checks for rejected runs before any ensemble CSV appears, then checks the accepted weights and scores. A two-unit AICc gap gives weights of about 0.731059 and 0.268941.

## Reproduce the 1918 influenza comparison in Python

Run this from the Python directory. All output goes into a temporary directory.

```python
from tempfile import TemporaryDirectory
import numpy as np
import quantdiffforecast as q
from quantdiffforecast.config import BUNDLED_DATA_DIR

with TemporaryDirectory() as folder:
    fixed = q.examples.options_forecast_EXP_flu1918_dist1_3().copy(
        input_dir=BUNDLED_DATA_DIR, output_dir=folder, B=10,
        numstartpoints=2, forecastingperiod=3)
    free = fixed.copy()
    free.params.fixI0 = 0
    models, labels = [fixed, free], ["Fixed", "Estimated"]
    for label, opts in zip(labels, models):
        fit = q.run_forecasting(opts, 1, 1, 17, 3, seed=1, plot=False, verbose=False)
        n, _ = q.effective_n(17, 1, opts.params.fixI0)
        print(label, n, fit.windows[0].AICc[0])
    for rule in (0, 1, "akaike"):
        try:
            q.run_ensemble(models, labels, rule, 17, 3, "flu", plot=False, verbose=False)
        except q.QuantDiffForecastError as exc:
            assert "Incompatible AICc" in str(exc) and "fixI0" in str(exc)
            print(exc)
        else:
            raise AssertionError("Expected an incompatible AICc error")
    pool = q.run_ensemble(models, labels, "equal", 17, 3, "flu", plot=False, verbose=False)
    np.testing.assert_allclose(pool["weights"], [[0.5, 0.5]])
```

This short regression uses ten bootstrap replicates to exercise the software. Use a larger bootstrap sample for inferential work.

## GitHub Actions results

On January 1, 2027, [run #9](https://github.com/gchowell/QuantDiffForecast-Toolbox/actions/runs/53146870218) passed all three jobs for the v2.5.1 release commit [`5c75c2d`](https://github.com/gchowell/QuantDiffForecast-Toolbox/commit/5c75c2d69419aa615ce6779a4c680cb8518a3993).

| Environment | Verified results |
| --- | --- |
| [MATLAB R2024a](https://github.com/gchowell/QuantDiffForecast-Toolbox/actions/runs/53146870218/job/164577011225) | Passed the shared regression suite, including `qdfTestAICcCompatibility()`, and the fitting, forecasting, plotting, parameter recovery and CSV export checks. The 1918 influenza forecast accepted all 300 bootstrap refits and produced 6,000 predictive draws. |
| [GNU Octave 7.3](https://github.com/gchowell/QuantDiffForecast-Toolbox/actions/runs/53146870218/job/164577011539) | Passed the shared regression suite, including `qdfTestAICcCompatibility()`, and the Octave influenza forecast. |
| [Python 3.12](https://github.com/gchowell/QuantDiffForecast-Toolbox/actions/runs/53146870218/job/164577011605) | Passed the full Python suite, including the AICc compatibility tests. |

## Local validation

The 1918 replay produced AICc values of 119.033043 for 16 informative observations and 110.641655 for 17. Weighting those numbers directly would give the second model about 98.52% of the weight. The revised runner rejected all three Akaike aliases and gave each member 50% when explicitly asked for equal weights.

| Environment | Result |
| --- | --- |
| Python 3.12.16 | 204 tests passed, including 11 AICc integration tests. Pytest reported 16 warnings. |
| GNU Octave 7.3.0, Statistics 1.5.3, Tablicious 0.4.7 | 19 shared regression functions and the Octave influenza forecast passed. Both initial-value settings matched all 10 held-out dates across 16 refits each. |
| GNU Octave 9.4.0, Statistics 1.7.3, Tablicious 0.4.7 | The focused AICc regression passed. This build lacked the SUNDIALS support required by `ode15s`, so the full suite could not complete on that build. |
| MATLAB | The changed MATLAB files passed a local static syntax check. See the GitHub Actions results above for the native MATLAB tests. |

Python used NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, Matplotlib 3.10.8 and joblib 1.5.3. The Octave checks run with plots disabled. The MATLAB-only optimization and graphics tests require native MATLAB and its toolboxes.
