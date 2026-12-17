"""The seventeen records do not certify four-line support."""

import numpy as np

from . import support_limit


def test_copied_component_with_coherent_compensation():
    r = support_limit.report()
    delta = np.abs(r["copy_alone_shift"])
    assert max(delta[:9]) < 1e-12
    assert max(delta[9:]) > 0.019
    assert r["cross_min"] > 0.0091
    assert 0.1735 < r["correction_norm"] < 0.1736
    assert r["positive_floor"] > 0.051
    assert abs(r["trace"] - 1) < 1e-12
    assert 0.04675 < r["leak"] < 0.04676
    np.testing.assert_allclose(r["training_shift"], np.zeros(17), rtol=0, atol=1e-12)
    np.testing.assert_allclose(
        r["held_shift"], [0.00275481, -0.00032199, 0.00114903], rtol=0, atol=1e-8
    )
