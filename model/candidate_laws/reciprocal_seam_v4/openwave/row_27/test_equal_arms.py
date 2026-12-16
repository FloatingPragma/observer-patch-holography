"""Reference-free endpoint checks on the first three aperture blocks."""

import json
from itertools import product
from math import sqrt

import numpy as np
import pytest

from . import equal_arms as arm


def test_receipt_and_equal_length():
    raw = json.loads(arm.faces.OUT.read_text())
    assert raw["runs"] == arm.faces.RUNS
    assert raw["both_signals_sha256"] == arm.faces.SIGNAL
    assert raw["rail_sha256"] == arm.faces.RAIL
    stored = json.loads(arm.OUT.read_text())
    result = arm.report()
    for key in ("signal", "rail"):
        assert result[key] == stored[key]
    for key, homes in (
        ("ABJ", [1597177764, 1597177784, 1597177432]),
        ("EDF", [1597177737, 1597177739, 1597177414]),
    ):
        row = result["first_three"][key]
        assert row["homes"] == homes
        for col, value in row.items():
            np.testing.assert_allclose(
                value, stored["first_three"][key][col], rtol=0, atol=1e-13
            )
        np.testing.assert_allclose(row["material_square"], 1, rtol=0, atol=1e-14)
        np.testing.assert_allclose(row["projected_square"], [1, (1 + 1 / sqrt(5)) / 2])
    raw["faces"]["F"] = raw["faces"]["H"]
    with pytest.raises(ValueError):
        arm.read("EDF", raw)


def test_aperture_sums_and_delays():
    record = json.loads(arm.faces.OUT.read_text())
    blocks = record["first_four"][:3]
    np.testing.assert_array_equal(blocks[0], np.eye(len(record["areas"])))
    for key, third, shift in (("ABJ", -1 / 81, -1 / 405), ("EDF", -1 / 108, 1 / 324)):
        row = arm.read(key, record)
        expected = np.array([[0, 0], [0, -1 / 9], [third, -25 / 81]])
        np.testing.assert_allclose(
            row["difference_coefficients"], expected, rtol=0, atol=1e-14
        )
        # Each measured coefficient has sensitivity at most 8 to entry errors.
        for signs in product((-1, 1), repeat=4):
            delta = np.reshape(signs, (2, 2)) * 8e-5
            assert np.linalg.det(expected[1:] + delta) < -0.00099
        for q in (0, 0.5, -1, 1 / sqrt(2), 1):

            def cross(i, j):
                def gain(k):
                    return q * sqrt(2) if k == 6 else 1

                return np.array(
                    [
                        sum(
                            gain(x) * gain(y) * u[x][y]
                            for x in record["faces"][i]
                            for y in record["faces"][j]
                        )
                        for u in blocks
                    ]
                )

            a, b, c = key
            p, r = cross(a, b), cross(a, c)
            np.testing.assert_allclose([p[0], r[0]], 1 + 2 * q * q)
            np.testing.assert_allclose(r - p, expected @ [1, q], rtol=0, atol=1e-14)
            if q == 0.5:
                np.testing.assert_allclose(row["cross"], [p, r], rtol=0, atol=1e-14)
                assert abs(row["normalized_difference"][1] + 1 / 27) < 1e-14

            def opposed(i):
                return cross(a, a) + cross(i, i) - cross(a, i) - cross(i, a)

            np.testing.assert_allclose(
                opposed(c) - opposed(b), [0, 0, shift], rtol=0, atol=2e-14
            )
            np.testing.assert_allclose(
                row["opposed"], [opposed(b), opposed(c)], rtol=0, atol=2e-14
            )

            # Two independent link gains, delays, one common convolution.
            def aligned(y, gain, delay):
                signal = np.pad(gain * np.convolve(y, [2, -0.75]), (delay, 0))
                j = np.flatnonzero(signal)[0]
                return signal[j : j + 3] / signal[j]

            assert not np.allclose(aligned(p, 2, 0), aligned(r, -3, 2))
            np.testing.assert_allclose(aligned(p, 2, 0), aligned(p, -3, 2))
