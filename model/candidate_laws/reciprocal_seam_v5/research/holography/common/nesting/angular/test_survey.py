"""Checks independent of the sensor selection and direct invariant formulas."""

import json
from fractions import Fraction as F
from itertools import product
from math import prod

import numpy as np

from . import survey as s


def test_replay():
    evidence = json.loads((s.HERE / "result.json").read_bytes())
    assert s.run() == evidence
    assert evidence["transverse_design"]["smaller_supports_tested"] == 8568
    assert evidence["optical_design"]["smaller_supports_tested"] == 43758
    assert {790, 1118} <= set(evidence["optical_design"]["held"])
    upper = evidence["synthetic_lapse_check_only"]["unit_volume_radius_case"][
        "area_over_4pi"
    ][1]
    assert upper < 0.999


def spherical(a):
    if any(t % 2 for t in a):
        return F(0)
    return F(prod(prod(range(1, t, 2)) for t in a), prod(range(1, sum(a) + 2, 2)))


def test_angular_monomials_and_unseen_mode():
    table, _, _ = s.o.calibration()
    x = s.o.signed(table[30, :, :, 1]) / s.o.GAIN
    for a in product(range(6), repeat=3):
        if sum(a) <= 5:
            empirical = np.prod(x**a, axis=1).mean()
            assert abs(empirical - float(spherical(a))) < 1e-12
    z = (x @ x[0]) ** 2
    assert np.max(abs((1 - z) * (z - 1 / 5) ** 2)) < 1e-12
    assert -F(1, 7) + F(7, 25) - F(11, 75) + F(1, 25) == F(16, 525)


def test_moments_by_products_of_monomials():
    # Direct integrals use only even powers and elementary double factorials.
    theta = [s.Q(i, 1000) for i in [2, -3, 4, 5, 6, -7, 8, -9, -10]]
    a = s.Q(11, 10)
    terms = [
        (0, 0, 0),
        (1, 0, 0),
        (0, 1, 0),
        (0, 0, 1),
        (2, 0, 0),
        (0, 2, 0),
        (0, 0, 2),
        (1, 1, 0),
        (1, 0, 1),
        (0, 1, 1),
    ]
    for power, coeff in enumerate(s.moments(theta, a), 2):
        direct = [F(0)] * (power + 1)
        for indices in product(range(10), repeat=power):
            exponents = tuple(map(sum, zip(*(terms[i] for i in indices), strict=True)))
            direct[sum(exponents) // 2] += spherical(exponents) * prod(
                F(str(([a] + theta)[i])) for i in indices
            )
        assert direct == [F(str(e)) for e in coeff]


def test_radius_error_control():
    zero = [s.Q(0)] * 9
    ident = s.Mat([[int(i == j) for i in range(9)] for j in range(9)])
    for h in [-1, 0, 1]:
        theta = zero[:]
        theta[3:6] = [s.Q(h, 100)] * 3
        interval = s.unit_ball(theta, ident, s.Q(0), s.Q(0))["area_over_4pi"]
        if h < 0:
            assert interval[1] < 1
        elif h > 0:
            assert interval[0] > 1
        else:
            assert interval[0] <= 1 <= interval[1]
