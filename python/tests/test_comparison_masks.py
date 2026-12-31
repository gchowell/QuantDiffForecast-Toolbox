"""A missing baseline interval must not suppress shared model scores."""
import numpy as np
import pandas as pd
import pytest

import quantdiffforecast as q
from quantdiffforecast.examples import options_forecast_EXP_flu1918_dist1_3


def model(tmp_path, rate):
    options = options_forecast_EXP_flu1918_dist1_3().copy(
        method1=0, dist1=1, B=2, numstartpoints=1, baseline_window=7,
        output_dir=str(tmp_path), printscreen1=False)
    options.model.name = f"EXP-{rate}"
    options.params.fixed[0] = 1
    options.params.initial[0] = rate
    return options


def test_short_and_long_histories_share_the_same_saved_forecasts(tmp_path):
    models = [model(tmp_path, r) for r in (.14, .21)]
    # Ten rows give three historical errors. Twelve give the required five.
    windows = [[1, 10], [1, 12]]
    for opts in models:
        for start, length in windows:
            q.run_forecasting(opts, start, start, length, 4, seed=13, plot=False, verbose=False)
    args = dict(horizon=4, labels=["A", "B"], verbose=False)
    short = q.compare_forecasts(models, windows[:1], save=False, **args)
    assert short["summary"].nTargets.tolist() == [4, 4]
    assert short["summary"].nTargetsBaseline.tolist() == [0, 0]
    paired_fields = ["WIS_paired", "WIS_baseline", "relWIS"]
    assert short["summary"][paired_fields].isna().all().all()
    assert short["byHorizon"][paired_fields].isna().all().all()

    both = q.compare_forecasts(models, windows, **args)
    off = q.compare_forecasts(models, windows, baseline="none", save=False, **args)
    absolute = ["MAE", "RMSE", "coverage50", "coverage95", "WIS", "WIS_log"]
    for key, count, expected in [("summary", "nTargets", 8), ("byHorizon", "nWindows", 2)]:
        table = both[key]
        assert (table[count] == expected).all() and table[count].equals(table[count + "Model"])
        assert (table[count + "Baseline"] == expected // 2).all()
        assert (off[key][count + "Baseline"] == 0).all()
        assert off[key][paired_fields].isna().all().all()
        pd.testing.assert_frame_equal(table[absolute], off[key][absolute])
        pd.testing.assert_frame_equal(pd.read_csv(both["savedFiles"][key]), table)

    for row in both["summary"].itertuples():
        targets = both["perHorizon"].query("model == @row.model")
        paired = targets[targets.windowsize == 12]
        assert row.WIS == pytest.approx(targets.WIS.mean())
        assert row.WIS_paired == pytest.approx(paired.WIS.mean())
        assert row.WIS_paired != pytest.approx(row.WIS)
        assert row.relWIS == pytest.approx(paired.WIS.mean() / paired.WIS_baseline.mean())
        leads = both["byHorizon"].query("model == @row.model")
        np.testing.assert_allclose(leads.WIS_paired, paired.WIS)
        np.testing.assert_allclose(leads.relWIS, paired.WIS / paired.WIS_baseline)


def test_perfect_baseline_and_missing_target(tmp_path):
    opt = model(tmp_path, .2).copy(input_dir=str(tmp_path), cadfilename1="constant")
    np.savetxt(tmp_path / "constant.txt", np.c_[np.arange(15), np.r_[np.full(14, 5), np.nan]])
    q.run_forecasting(opt, 1, 1, 12, 3, seed=13, plot=False, verbose=False)
    result = q.compare_forecasts(opt, [[1, 12]], 3, save=False, verbose=False)
    row = result["summary"].iloc[0]
    assert row.nTargets == row.nTargetsBaseline == 2
    assert row.WIS_baseline == 0 and row.WIS_paired == row.WIS > 0
    assert np.isnan(row.relWIS) and np.isnan(row.coverage95)
    leads = result["byHorizon"]
    assert leads.nWindowsModel.tolist() == leads.nWindowsBaseline.tolist() == [1, 1, 0]
    assert leads.relWIS.isna().all() and np.isnan(leads.WIS.iloc[-1])
