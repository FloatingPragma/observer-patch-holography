"""Direct vacancy observations and a held conversion of the electric phase."""

import json
from math import asin, log, sqrt

import numpy as np

from . import idle_link as m

DATA = json.loads(m.OUT.read_bytes())


def test_ratios_and_held_hit():
    assert DATA == m.read()
    a, b = m.crossing()[0]
    phi = np.array([3, 5]) / 108
    for case in [*DATA["trials"].values(), DATA["control_extra_psi_01"]]:
        rates = np.array(case["hits"]) / m.UNIT
        sharp = np.array(case["sharp"]) / m.UNIT
        assert np.allclose(
            rates[..., 0] + rates[..., 1],
            rates[..., 2] + rates[..., 3],
            rtol=0,
            atol=3e-11,
        )
        z = m.fringe(rates)
        assert abs(z).min() > 0.12
        angle = phi + np.array([case.get("radians", 0), 0])
        np.testing.assert_allclose(z[1], z[0] * np.exp(1j * angle), rtol=0, atol=2e-11)
        predicted = (
            abs(a) ** 2 * sharp[2]
            + abs(b) ** 2 * sharp[3]
            + 2 * (a * b.conjugate() * np.exp(1j * angle[0]) * z[0, 0]).real
        )
        assert abs(predicted - sharp[4]) < 2e-11
    prec = 2 * asin(sqrt(2) * 1e-5 / 0.12)
    assert prec < 0.000236
    assert -2 * sum(log(1 - prec / k) for k in phi) < 0.028
    ctl = DATA["control_extra_psi_01"]["sharp"]
    psi = DATA["trials"]["psi"]["sharp"]
    assert ctl[:4] == psi[:4]
    assert psi[-1] - ctl[-1] > 0.000297 * m.UNIT


def test_native_psi_and_early_nulls():
    # Independently use Sector.evolve on the supplied coherent column.
    s = m.sector((1, 1, 1, 2, 3, 0))
    ids = [s.owners.index(i) for i in m.SITES]
    words = np.array(s.words)[:, ids]
    occupied = words[:, 5] == 0
    _, x, y = m.contact_clock.c.score_clock.launches()
    w = (x + (-5 + 1j * sqrt(11)) * y / 6) / sqrt(20)
    v = np.zeros(len(words), complex)
    v[occupied] = w[np.ravel_multi_index((words[occupied, :5] - 1).T, (3,) * 5)]
    rates = DATA["trials"]["psi"]
    for j, n in enumerate((8, 9)):
        actual = s.evolve(n, v)
        for edge in (0, 1):
            pos = words[:, edge] == 0
            pairs = s.swaps[edge + 3, pos]
            visible = actual[pos] @ actual[pairs].conj()
            measured = m.fringe(np.array(rates["hits"][j][edge]) / m.UNIT)
            assert abs(visible - measured) < 1e-11
    assert (
        abs(
            sum(abs(s.evolve(10, v)[words[:, 0] == 0]) ** 2)
            - rates["sharp"][-1] / m.UNIT
        )
        < 1e-11
    )
    assert abs(s.evolve(6, v)[words[:, 0] == 0]).max() < 1e-12
    assert abs(s.evolve(4, v)[words[:, 1] == 0]).max() < 1e-12


def test_regular_radial_control():
    # Regular a priori interior with the required three moments, p=0.
    from fractions import Fraction as F
    from scipy.integrate import quad

    coeff = {k: F(105, 2) * w for k, w in ((3, F(1, 3)), (5, F(2, 5)), (7, F(-3, 7)))}
    assert sum(coeff.values()) == 16
    assert sum(k * v for k, v in coeff.items()) == 0
    interior = sum(v / (k + 2) for k, v in coeff.items())
    assert [interior + 8 * (j * j - 1) for j in [1, 2, 3]] == [4, 28, 68]

    def electric(x):
        if x > 1:
            return 16 / x + 16 * (1 - 1 / x)
        return sum(
            v * (x ** (k - 1) + (x ** (k - 1) - 1) / (k - 1)) for k, v in coeff.items()
        )

    assert abs(quad(electric, 0, 1)[0]) < 1e-12
    assert abs(quad(electric, 1, 2)[0] - 16) < 1e-12
    # Keep these unconstrained apparatus changes distinct from the metric slope.
    assert abs(quad(lambda x: electric(x) - 16, 1, 2)[0]) < 1e-12
