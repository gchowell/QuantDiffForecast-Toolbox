"""Common AICc fixture: 20 informative observations and two fitted growth parameters."""
import math

import numpy as np
import pytest
from quantdiffforecast.core import get_aicc
from quantdiffforecast.runners import aicc_table


@pytest.mark.parametrize("method", [0, 1, 3, 4, 5, 6])
def test_ranking_components(method, tmp_path):
    adjust = 3 if method in (1, 2, 3, 4, 5) else 0
    score, raw_first, raw_second, k, *_ = get_aicc(method, method, 2, 0, 40, 20, adjust)
    expected_k = 2 + {0: 1, 1: 0, 2: 0, 3: 1, 4: 1, 5: 2, 6: 1}[method]
    penalty = 2 * expected_k + 2 * expected_k * (expected_k + 1) / (20 - expected_k - 1)
    fit = {0: 20 * (math.log(2) + math.log(2 * math.pi) + 1),
           6: 40 * (math.log(4) + 1)}.get(method, 86)
    assert k == expected_k
    assert score == pytest.approx(fit + penalty)
    table = aicc_table([[1, score, raw_first, raw_second, k]], method, 20)
    np.testing.assert_allclose(table[["neg2_log_likelihood", "complexity_penalty"]], [[fit, penalty]])
