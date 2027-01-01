"""Exercise the Python presets against the defaults in qdfTestExampleDefaults.m."""
from dataclasses import asdict

import numpy as np
import pytest

from quantdiffforecast import examples as ex, initial_conditions, observation_curve, run_simulate, solve_ode
from quantdiffforecast.bootstrap import status_for
from quantdiffforecast.config import BUNDLED_DATA_DIR, load_data, make_window, validate_options


# MATLAB options function, method and noise code, calibration rows.
PRESETS = [
    ("options_fit", 3, 17),
    ("options_fit_SEIR1", 1, 40),
    ("options_fit_SEIR_flu1918", 0, 17),
    ("options_fit_SEIR_flu1918_dist1_0", 0, 17),
    ("options_fit_SEIR_flu1918_dist1_1", 1, 17),
    ("options_fit_SEIR_flu1918_dist1_3", 3, 17),
    ("options_fit_SEIR_flu1918_PL_B", 3, 17),
    ("options_fit_SEIR_flu1918_PL_C", 3, 17),
    ("options_fit_SEIR_flu1918_PL_E", 1, 17),
    ("options_fit_SEIR_flu1918_PL_F", 3, 17),
    ("options_fit_SEIR_unreported_covid_spain_dist1_1", 1, 60),
    ("options_fit_SEIR_unreported_covid_spain_dist1_3", 3, 60),
    ("options_forecast", 3, 17),
    ("options_forecast_SEIR_flu1918", 0, 17),
    ("options_forecast_SEIR_flu1918_dist1_0", 0, 17),
    ("options_forecast_SEIR_flu1918_dist1_1", 1, 17),
    ("options_forecast_SEIR_flu1918_dist1_3", 3, 17),
    ("options_forecast_SEIR_flu1918_IC", 3, 17),
    ("options_forecast_EXP_flu1918_dist1_3", 3, 17),
    ("options_forecast_GGM_flu1918", 0, 17),
    ("options_forecast_PII_EXPO_r_dist1_3", 3, 30),
    ("options_forecast_PII_EXPO_r_dist1_5", 5, 30),
]


@pytest.mark.parametrize("name,method,window", PRESETS)
def test_matlab_example_defaults(name, method, window):
    o = getattr(ex, name)()
    validate_options(o)
    p = o.params
    forecast = name.startswith("options_forecast")
    rolling = name.endswith("_IC")
    assert o.name == name
    assert (o.method1, o.dist1, o.B) == (method, method, 300)
    assert o.numstartpoints == (20 if "spain" in name else 10)
    assert (o.windowsize1, o.tstart1, o.tend1) == (window, 1, 3 if rolling else 1)
    assert o.forecastingperiod == (10 if forecast else 0)
    assert not forecast or o.getperformance
    assert o.baseline_window == (7 if forecast and window == 17 else 1)
    assert o.printscreen1 == (name not in {"options_fit_SEIR1", "options_forecast_SEIR_flu1918"}
                              and "_PII_" not in name)
    assert p.fixI0 == (name not in {"options_fit_SEIR_flu1918_PL_F", "options_forecast_GGM_flu1918"})
    assert not p.conditionBootstrapOnFirst
    assert p.logscale == (name != "options_forecast_GGM_flu1918")
    assert p.polish == p.useParallel == (not name.endswith("_PL_C"))
    assert p.optimOptions is None
    assert (p.bootstrapMinAcceptance, p.bootstrapReviewThreshold) == (0.95, 0.99)
    assert [status_for(o.B, n, p.bootstrapMinAcceptance, p.bootstrapReviewThreshold)
            for n in (300, 297, 296, 285, 284)] == ["PASS", "PASS WITH WARNING", "REVIEW", "REVIEW", "FAIL"]

    # Check all windows at the initial parameter values without running a bootstrap.
    if "_PII_" in name:
        data = run_simulate(o, seed=1)[1]
    else:
        data = load_data(o.copy(input_dir=BUNDLED_DATA_DIR))
    length = window + o.forecastingperiod
    assert len(data) >= o.tend1 - 1 + length
    for start in range(o.tstart1, o.tend1 + 1):
        o.vars.window = make_window(data, start, window)
        first = o.vars.window.firstObs
        state = initial_conditions(np.r_[p.initial, first], p, o.vars)
        if rolling:
            assert state[3] == data[:start - 1, 1].sum()
            assert state[:4].sum() == pytest.approx(p.initial[3])
        values = solve_ode(o.model.fc, np.arange(length), state, p.initial, p.extra0)
        fitted = observation_curve(values, o.vars)
        assert np.isfinite(fitted).all()
        np.testing.assert_allclose(fitted[0], first[0])


@pytest.mark.parametrize("prefix", ["options_fit", "options_forecast"])
def test_flu_aliases_and_noise_models(prefix):
    flu = prefix + "_SEIR_flu1918"
    default = getattr(ex, prefix)()
    named = getattr(ex, flu + "_dist1_3")()
    np.testing.assert_equal(asdict(default), asdict(named.copy(name=prefix)))
    for method in (0, 1):
        name = flu + "_dist1_" + str(method)
        expected = named.copy(name=name, method1=method, dist1=method)
        np.testing.assert_equal(asdict(getattr(ex, name)()), asdict(expected))
    gaussian = getattr(ex, flu + "_dist1_0")()
    expected = gaussian.copy(name=flu, printscreen1=(prefix == "options_fit"))
    np.testing.assert_equal(asdict(getattr(ex, flu)()), asdict(expected))


def test_profile_parameters_and_initial_states():
    for factory in (ex.options_fit_SEIR_flu1918_PL_B, ex.options_fit_SEIR_flu1918_PL_E):
        np.testing.assert_array_equal(factory().params.fixed, [0, 0, 0, 1])
    case_c = ex.options_fit_SEIR_flu1918_PL_C()
    np.testing.assert_array_equal(case_c.params.fixed, [0, 1, 1, 0])
    z = np.r_[case_c.params.initial, 5]
    z[3] = 1000
    np.testing.assert_equal(initial_conditions(z, case_c.params, case_c.vars), [996, 0, 4, 0, 5])
    case_f = ex.options_fit_SEIR_flu1918_PL_F()
    np.testing.assert_array_equal(case_f.params.fixed, [0, 1, 1, 1])
    assert case_f.params.fixI0 == 0
    assert ex.options_fit().params.fixI0 == 1


def test_simulated_poisson_example():
    o = ex.options_fit_SEIR1()
    assert o.cadfilename_txt() == "curve-SEIR-simulated-poisson.txt"
    np.testing.assert_allclose(o.params.initial, [0.6, 1 / 2, 1 / 3, 100000])
    np.testing.assert_array_equal(o.vars.initial, [99995, 0, 5, 0, 5])
