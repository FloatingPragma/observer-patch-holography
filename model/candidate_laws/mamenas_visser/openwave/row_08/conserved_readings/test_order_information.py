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


def test_average_sign_errors_cannot_certify_uniform_order_loss():
    ident = np.eye(36)
    swap = ident.reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    odd = (ident - swap) / 2
    inputs = ident[:, [3, 18]]
    missed = (inputs[:, 0] - inputs[:, 1]) / math.sqrt(2)
    reported_minus = odd - np.outer(missed, missed)
    np.testing.assert_allclose(reported_minus @ reported_minus, reported_minus, atol=1e-14)
    np.testing.assert_allclose((ident - reported_minus) @ inputs, inputs, atol=1e-14)
    average_wrong = np.trace(odd - reported_minus) / np.trace(odd)
    assert average_wrong == pytest.approx(1 / 15)
    assert visibility_bound(0, average_wrong) < .26  # Invalid as a bound for these two inputs.
