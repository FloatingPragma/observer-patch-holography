"""Independent one-bridge checks on the reserve shell and booked calibration."""

from itertools import product

import numpy as np

from . import code_check as check
from . import rule


def test_paid_shell_is_the_proposed_rule():
    for a, b, f in product(range(6), range(6), range(-3, 4)):
        for reserve in range(10 - f * f):
            src = a, b, f, reserve
            expected = rule.exchange(*src)
            t = expected.term
            out = check.paid(*src)
            assert out == (t.left, t.right, t.flux, expected.reserve)
            assert out[-1] + out[-2] ** 2 == f * f + reserve
            assert check.paid(*out) == src


def test_route_and_funding():
    q = np.array([1, 1, 1, 0, -3])
    prices = np.array([23, 23, 23, 14, 14])
    for level, n in product(range(10), (0, 1, 2, 3, 6)):
        phase = np.exp(-1j * n * (prices + level) / 108)
        odd = (-1j) ** n
        moved = np.where(level >= q * q, (1 - odd) / 2, 0)
        np.testing.assert_allclose(
            check.launch(n, level),
            phase * np.array([1 - moved, moved]),
            rtol=0,
            atol=1e-13,
        )
    # At two visits the phase correction recovers every matrix unit.
    _, arrive = check.launch()
    v = np.diag(arrive * np.exp(2j * (prices + 9) / 108))
    for matrix in np.eye(25).reshape(25, 5, 5):
        np.testing.assert_allclose(v @ matrix @ v.conj().T, matrix, rtol=0, atol=1e-13)
    marks = check.sectors()
    assert {k: int(v.sum()) for k, v in marks.items()} == {
        (0, 9, 0, None): 11,
        (-3, 0, 3, None): 1,
        (3, 0, -3, None): 1,
    }


def test_table_and_controls():
    result = check.run()
    assert result["probabilities"] == 904320
    assert result["max_error"] < 5e-12 and result["absence_max"] < 1e-24
    assert (
        abs(result["bell"] - 1) < 1e-13
        and abs(result["bell_with_copy"] - 11 / 25) < 1e-13
    )
    assert result["paid"]["rank"] == [9, 10, 12]
    assert result["paid"]["joint_min"] > 0.004
    assert result["no_held_correction"]["rank"] == [10, 10, 12]
    assert result["no_held_correction"]["max_shift"] > 0.033
    assert result["copied_arrival_reserve"]["rank"] == [4, 8, 8]
    assert result["copied_arrival_reserve"]["max_shift"] > 0.199
