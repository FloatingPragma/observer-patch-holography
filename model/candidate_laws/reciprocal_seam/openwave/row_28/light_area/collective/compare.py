"""Compare the projected electric action with the quadratic response in every direction."""

from fractions import Fraction as Q
import numpy as np


def matrix(triple):
    x, y, z = map(Q, triple)
    return np.array([[x, y], [y, z]], object)


def inverse(a):
    x, y = a[0]
    u, z = a[1]
    assert u == y and x > 0 and x * z > y * y
    return np.array([[z, -y], [-y, x]], object) / (x * z - y * y)


def positive(a):
    return a[0, 0] > 0 and a[0, 1] == a[1, 0] and a[0, 0] * a[1, 1] > a[0, 1] ** 2


def check(vector, waves, step):
    h = matrix([2, 1, 2])
    vmin = step * h @ inverse(matrix(vector["upper"])) @ h
    vmax = step * h @ inverse(matrix(vector["lower"])) @ h
    w = matrix(waves["mean_matrix"])
    # Retrospective rational outward bounds in every direction, not a tolerance.
    assert positive(w - Q("1.0021") * vmax)
    assert positive(Q("1.0075") * vmin - w)
    assert not positive(w - Q("1.0022") * vmin)
    assert not positive(Q("1.0074") * vmax - w)
    # The fully enrolled comparison gives a different prediction.
    assert positive(w - Q("1.6") * step * h)
    # The receipt expresses coarea in squared light ticks per owner.
    a, b = [Q(p, 10**9) for p in vector["area_billionths"]]
    assert a > 0 and b > a
    assert a * a * Q("1.70116") ** 2 > Q(27, 4) > b * b * Q("1.70115") ** 2
    floor = Q(waves["magnetic_test"]["area_floor"])
    assert b < floor and Q(waves["core_windows"][-1][-1], 10**9) < floor
    return dict(
        every_direction_above="1.0021",
        every_direction_below="1.0075",
        coefficient_ratio=["1.70115", "1.70116"],
    )
