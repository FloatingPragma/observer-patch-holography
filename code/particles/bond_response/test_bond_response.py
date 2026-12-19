"""Check the static bond susceptibility by solving two perturbed equilibria."""

import numpy as np
import pytest
from scipy.optimize import root

from bond_response import bounds


def alignment(adjacent, change):
    # Solve in the two independent axial coordinates. Only the 8–0 bond changes.
    def residual(c):
        sums = 1 + 4 * c
        neighbors = 5 * (2 - adjacent) + adjacent * sums[::-1]
        neighbors[0] += 5 * change
        determinant = 128 / 27 * c * (1 - c**2)**2 * (1 - 16 * c**2)
        return -0.4 * sums - 0.35 * determinant - 0.0016 * neighbors

    sol = root(residual, [-0.25, -0.25], tol=1e-12)
    assert np.max(abs(sol.fun)) < 1e-12 and np.all((-0.25 < sol.x) & (sol.x < -0.23))
    return 5 * (1 + 4 * sol.x[0])


@pytest.mark.parametrize("adjacent,expected", [(0, 0.1774415180), (1, 0.1419446384)])
def test_bond_reading(adjacent, expected):
    modes, response = bounds(adjacent)
    for lo, hi in (*modes, response):
        assert 0 < lo <= hi and hi - lo < 1e-12
    step = 1e-4
    slope = (alignment(adjacent, step) - alignment(adjacent, -step)) / (2 * step)
    assert float(response[0]) == pytest.approx(slope, abs=1e-9)
    assert float(response[0]) == pytest.approx(expected, abs=5e-11)


def test_both_accessible_modes_stiffen():
    separated, s = bounds(0)
    adjacent, a = bounds(1)
    assert separated[0] == separated[1]
    assert separated[1][1] < adjacent[0][0] < adjacent[0][1] < adjacent[1][0]
    assert s[0] > a[1]
