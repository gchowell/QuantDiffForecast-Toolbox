"""Shared regression for the named weights and their use in each toolbox's pool."""
import csv
import numpy as np
import pytest
from quantdiffforecast import ensemble_weights, linear_pool
from quantdiffforecast.weight_rules import write_ensemble_weights


def weights(code, wis):
    aicc = np.array([2., 6., 4.])
    return ensemble_weights(code, aicc, wis)[0]


def test_rule_names_and_unequal_draw_counts(tmp_path):
    wis = np.array([1., 2., 4.])
    members = [np.array([[1., 1.]]), np.array([[10.]]), np.array([[20., 20., 20.]])]
    expected = [np.array([4, 2, 1])/7, np.array([0.5465493872661796, 0.33149896042409155, 0.12195165230972888])]
    for k, rule in enumerate(["inverse_calibration_wis", "softmax_calibration_wis"]):
        code = 2 + k
        w = weights(rule, wis)
        np.testing.assert_allclose(w, expected[k], atol=1e-14)
        np.testing.assert_allclose(weights(code, wis*100), w, atol=1e-14)
        actual = linear_pool(w, members, [0.56], Nens=0)[0].item()
        assert actual == pytest.approx([1.0, 10.0][k])
        path = tmp_path / "weights.csv"
        write_ensemble_weights(path, ["first", "second", "third"], code, w, [2, 6, 4], wis)
        with path.open() as stream:
            rows = list(csv.DictReader(stream))
        assert [row["weight_rule"] for row in rows] == [rule] * 3
        np.testing.assert_allclose([float(row["weight"]) for row in rows], expected[k])
    for rule in ["equal", "akaike"]:
        np.testing.assert_allclose(weights(rule, wis), weights(-1 if rule == "equal" else 1, wis))
    np.testing.assert_allclose(weights(3, [4., 4., 4.]), np.ones(3)/3)


def test_exact_percentile_boundary():
    members = [np.arange(1., 101.).reshape(1, -1)] * 2
    actual = linear_pool([0.5014, 0.4986], members, [0.99], Nens=0)[0]
    np.testing.assert_array_equal(actual, [[99.]])
