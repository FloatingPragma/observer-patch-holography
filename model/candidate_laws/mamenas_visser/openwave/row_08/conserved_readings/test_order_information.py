import math

import numpy as np
import pytest

from .order_information import compare_orders, verify_native_instrument, visibility_bound


@pytest.mark.parametrize("even,odd,weak_distance", [
    (0, 0, 0), (0.1, 0.1, 0.6), (0.2, 0, math.sqrt(0.2)),
    (0.5, 0.5, 1), (0.95, 0.8, math.sqrt(0.04) + math.sqrt(0.19)),
])
def test_sign_calibration_and_order_meter(even, odd, weak_distance):
    output = compare_orders(even, odd)
    assert output["weak"]["distance"] == pytest.approx(weak_distance, abs=1e-12)
    assert output["noisy_sharp"]["distance"] == pytest.approx(0, abs=1e-12)
    for bank in output.values():
        assert np.asarray(bank["sign_left_right_source"]).shape == (2, 6, 6, 2)
    expected_bound = 1 if even + odd >= 1 else weak_distance
    assert visibility_bound(even, odd) == pytest.approx(expected_bound)


def test_exact_native_erasure_and_failed_calibrations():
    assert verify_native_instrument() < 2e-12
    for invalid in (math.nan, math.inf, -.01, 1.01):
        with pytest.raises(ValueError):
            visibility_bound(invalid, 0.0)
        with pytest.raises(ValueError):
            visibility_bound(0.0, invalid)
