"""Independent tests of entropy sign, identical neighbours and shell conversion."""

from fractions import Fraction as F
from itertools import product
import json
from math import sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from . import finite_surplus as m


def series(x):
    """Lower bound for log x on [1,2], error below 1e-16."""
    t = (x - 1) / (x + 1)
    assert 0 <= t <= F(1, 3)
    assert 2 * t**33 / (33 * (1 - t * t)) < F(1, 10**16)
    return 2 * sum(t**n / n for n in range(1, 33, 2))


def price(x):
    n = 0
    while x > 2:
        x /= 2
        n += 1
    assert n < 9
    return n * series(F(2)) + series(x)


def bounds(repeat, match):
    # Include rounding of the displayed rates. Each population is affine
    # separately in the two rates and the square root.
    def inverse(r, c, y):
        p = 3 - 4 * r
        s = (4 * c + 1 - 4 * p) / 3
        h = (1 - s) / 2 + y * (p - (1 - s) / 2)
        assert 0 < s < 1 and 0 < h < 1 - s
        return (s, 1 - s - h, h)

    def cross(w, v):
        return sum(a * price(r / b) for a, b, r in zip(w, v, [10, 8, 8], strict=True))

    a, b = F(repeat), F(match)
    e = F("0.00010001")
    y = F("2.64575131")
    z = y + F(1, 10**8)
    assert y * y < 7 < z * z
    corners = [
        inverse(r, c, t) for r, c, t in product([a - e, a + e], [b - e, b + e], [y, z])
    ]
    center = inverse(a, b, y)
    return (
        min(cross(w, w) for w in corners),
        max(cross(w, center) for w in corners) + F(1, 10**15),
    )


def test_sign_with_rate_errors():
    a, b = bounds("0.69403099", "0.35986227")
    c, d = bounds("0.67307692", "0.34615385")
    e, f = bounds("0.67307692", "0.46009048")
    assert F(".04450") < c - b < d - a < F(".04539")
    assert F("-.21166") < e - b < f - a < F("-.20901")


def test_replay_and_whole_neighbour_inputs():
    r = m.run()
    m.pc.d.check(r, json.loads(m.OUT.read_bytes()))
    a, b = r["uniform"], r["same_adjacent"]
    assert a["interval"][0] > 0.04450 and b["interval"][1] < -0.20901
    for name in ("relative_action_per_sweep", "modular_change", "repeat_16"):
        assert abs(a[name] - b[name]) < 1e-13
    # At both parities of the sweep, compare the full neighbouring registers.
    gates = m.pc.a.layer_matrices()
    branches = list(m.pc.d.branches(m.pc.d.setup(gates)[0]))
    diff = sum(
        x * p
        for x, p in zip(
            np.subtract(a["inferred"], b["inferred"]), branches, strict=True
        )
    )
    trial = diff
    for gate in gates:
        for link in (0, 1):
            np.testing.assert_allclose(m.pc.a.pair(trial, link), 0, atol=2e-14)
        trial = gate @ trial @ gate.conj().T
    np.testing.assert_allclose(trial, diff, atol=2e-14)
    assert r["physical_area"] is r["proper_volume"] is r["exterior_mass"] is None


def test_independent_radial_surveys():
    floor = 0.81
    x = m.compactness(0.01, floor)
    assert 0.01709 < x["linear"] < x["integral"] < 0.01975 < x["envelope"] < 0.01976
    for h in (0.001, 0.08, 0.18):
        # Regular centre, constant density and same mass pushed to the rim.
        for n in (2, 6):
            volume = quad(lambda t: 3 * t * t / sqrt(1 - h * t**n), 0, 1)[0]
            d = 1 - volume ** (-2 / 3)
            bounds = m.compactness(d, floor)
            assert bounds["peak"] <= h and bounds["envelope"] < h
        # Same boundary, f constant outside a tiny core up to the cap.
        t0 = h / (1 - floor)
        exact = quad(
            lambda t: 3 * t * t / sqrt(1 - min(h / t, 1 - floor)),
            0,
            1,
            points=[t0],
            epsabs=1e-14,
            epsrel=1e-13,
        )[0]
        assert abs(m.excess_cap(h, floor) - (exact - 1)) < 1e-12
    with pytest.raises(ValueError):
        m.compactness(0.10, floor)


def test_drop_monotonicity():
    # f=1 at the surface and outside, f'(1)=0, regular centre, y>=.9.
    excess = quad(lambda t: 3 * t * t / sqrt(1 - 3 * t * t * (1 - t) ** 2), 0, 1)[0] - 1
    assert excess > 0.04
    assert m.compactness(1 - (1 + excess) ** (-2 / 3), 0.81)["linear"] > 0
