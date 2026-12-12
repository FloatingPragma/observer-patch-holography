"""Checks of the sign prediction on separate and correlated colour pairs."""

import json
from math import pi, sin
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.area import read

HERE = Path(__file__).resolve().parent
ATOL = 3e-13


def test_receipt():
    result = read.record()
    assert result == json.loads((HERE / "receipt.json").read_bytes())
    assert result["sites"] == [1597151113, 1597151118, 1597151106, 1597150785]
    assert result["archived_trials"] is False
    for labels in [result["active_labels"], result["controls"]["correlated"]["active_labels"]]:
        holdings = zip(result["sites"] + result["reserve"],
                       labels + result["reserve_labels"], strict=True)
        for owner, stock in holdings:
            charge = sum(((i == owner) - (j == owner)) * f for i, j, f in result["fields"])
            assert charge == read.ball.CHARGE_THIRDS[stock]
    for row, area in zip(result["settings"], [1, 0.75, 0.5, 0.25, 0], strict=True):
        assert row["signed_area"] == area
        assert row["trace"] == 2 * area
        assert row["Z"] == [area / 2, -area / 2]


def test_equal_area_and_different_trace():
    both = read.compare(pi / 4, pi / 4)
    unequal = read.compare(0, pi / 3)
    assert both["signed_area"] == unequal["signed_area"] == 0.5
    assert both["trace"] == 1 and unequal["trace"] == 1.25
    assert read.compare(0, 0, read.X, read.X)["Z"] == [0, 0]
    assert read.compare(0, 0, read.Y, read.X)["signed_area"] == -1


def test_marginals_cannot_certify_independence():
    centre = read.prepare(pi / 2, pi / 2)
    other = read.paired_control()
    assert read.local_signs(centre) == read.local_signs(other) == [[0, 0, 0]] * 2
    assert np.allclose(read.turns(centre), [0, 0], atol=ATOL, rtol=0)
    assert np.allclose(read.turns(other), [-1, 1], atol=ATOL, rtol=0)


@pytest.mark.parametrize("h", [0, 0.37, pi / 2, -1.9, pi])
def test_tilted_inputs_and_all_three_components(h):
    # Check the cyclic extensions and the held-reference decoder with
    # axes and unequal preparation angles outside the receipt table.
    def frame(axis):
        v = np.array(axis) / np.linalg.norm(axis)
        u = sum(q * sigma for q, sigma in zip(v, read.ball.PAULI, strict=True))
        return expm(-0.5j * u * 1.17)

    def expected(angle, unitary):
        ket = unitary[:, 0]
        return np.cos(angle) * np.array(
            [np.vdot(ket, axis @ ket).real for axis in read.ball.PAULI]
        )

    a, b = 0.23, 0.92
    first, second = frame([3, -1, 1]), frame([1, -2, -4])
    x, y = expected(a, first), expected(b, second)
    np.testing.assert_allclose(read.components(a, first, True), x, atol=ATOL, rtol=0)
    np.testing.assert_allclose(read.components(b, second, False), y, atol=ATOL, rtol=0)
    pair = read.prepare(a, b, first, second)
    shifts = [p - m for p, m in (read.turns(pair, i, h) for i in range(3))]
    np.testing.assert_allclose(shifts, sin(h) * np.cross(x, y), atol=ATOL, rtol=0)
