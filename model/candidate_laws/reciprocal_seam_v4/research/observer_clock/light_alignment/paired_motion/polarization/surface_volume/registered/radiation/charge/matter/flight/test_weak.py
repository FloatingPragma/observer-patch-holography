"""Check the perturbation coefficient independently of the size-two resolvents."""

from itertools import combinations

import numpy as np
import pytest
from flint import arb

from . import binary, weak


def test_virtual_term_polynomial():
    # A quadratic in four components. Values on this interpolation set use
    # only small dyadic complex numbers, exactly representable in binary64.
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    gamma = [np.kron(x, spin) for spin in (x, y, z)]
    beta = np.kron(z, np.eye(2))
    gammas = [*gamma, beta]
    up = np.kron(np.eye(2), np.diag([1, 0]))
    eye = np.eye(4)

    def variation(b, r):
        q = (eye+b)/2
        p = eye-q
        h = eye-r
        s = 2*r-eye

        def two(a, occupied):
            partner = beta @ a @ beta
            return 2*(np.trace(a @ occupied)*np.trace(partner @ occupied)
                      - np.trace(a @ occupied @ partner @ occupied))

        return (np.trace(p @ s @ q @ s)+two(q, r)+two(p, h)
                +4*np.trace(q @ r)*np.trace(p @ h))

    def difference(b, axis):
        total = 0
        for sign in (-1, 1):
            r = (eye+sign*axis)/2
            down = r @ (eye-up)
            total += (variation(b, down)+variation(b, down+up)-2*variation(b, r))/4
        return total

    unit = np.eye(4)
    for point in (np.zeros(4), *unit, *(-unit), *(a+b for a, b in combinations(unit, 2))):
        matrix = sum(a*g for a, g in zip(point, gammas, strict=True))
        assert difference(matrix, beta)-2*difference(matrix, gamma[2]) == -2*point[3]**2


@pytest.mark.parametrize("shape", binary.SHAPES)
def test_reserved_change_of_sign(shape):
    predicted = weak.slope(shape)
    orientation = -1 if shape[0] == 1 else 1
    assert orientation*predicted["coefficient"] > 0
    for divisor in (1, 16, 32):
        actual = binary.predict(shape, divisor)
        assert orientation*(actual["product"]-arb(2)/3) > 0
        assert abs(actual["coefficient"]-predicted["coefficient"]) < arb(".0011")/divisor
        assert abs(actual["rest"]*12*divisor-predicted["linear"]) < arb("1e-13")


@pytest.mark.parametrize("n", (4, 3))
def test_coefficient_on_larger_rings(n):
    predicted = float(weak.slope((1, 1, n))["coefficient"])
    assert predicted < 0
    for divisor in (16, 32):
        measured = weak.ring_check(n, divisor)
        assert abs(measured-predicted) < .0004/divisor


def test_three_direction_correction_is_positive():
    for side in (3, 4, 5, 8, 16):
        result = weak.slope((side,)*3)
        assert result["lateral"] > result["virtual"] > 0
