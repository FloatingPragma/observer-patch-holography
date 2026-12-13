"""Check held readings and the affine, idle-duration and calendar controls."""

import json
from math import hypot, pi, sin
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import clock as c


def test_saved():
    check(c.read(), json.loads(Path(c.__file__).with_suffix(".json").read_bytes()))


def test_calibration():
    stamps = c.logs([[(c.A, c.B)], [(c.B, c.D)], [(c.B, c.C)], [], []])
    reference = c.dates(stamps, c.fit(stamps, c.A))
    # Different display rates and zeros are harmless.
    scaled = {
        (i, j): [(i + 1) * n - i**2 for n in times] for (i, j), times in stamps.items()
    }
    dates = c.dates(scaled, c.fit(scaled, c.A))
    for key in stamps:
        assert dates[key] == [(c.A + 1) * n - c.A**2 for n in reference[key]]
    # An order-preserving hand can agree at both fitted visits.
    warped = stamps | {(c.C, c.B): [0, 5, 11]}
    times = c.dates(warped, c.fit(warped, c.A))
    assert times[c.C, c.B][:2] == times[c.B, c.C][:2]
    assert times[c.C, c.B][2] - times[c.B, c.C][2] == 1


def test_interference():
    # Independent five-owner full service with inserted electric-only waits.
    chi, g = 1 / 108, pi / 4
    w = hypot(g, 9 * chi / 2)
    t = (g * sin(w) / w) ** 2
    for period in c.LENGTHS:
        v = np.eye(5, dtype=complex)[0]
        layers = [[(0, 1)], [(1, 3)], [(1, 2), (3, 4)]] + [[]] * (period - 3)
        for k, layer in enumerate(layers + layers[:3]):
            h = 9 * chi * np.diag([0, 1, 2, 2, 3])
            for i, j in layer:
                b = np.eye(5)[i] - np.eye(5)[j]
                h += g * np.outer(b, b)
            v = expm(-1j * h) @ v
            if k == period:
                left = abs(v[0]) ** 2
        formula = (1 - t) ** 2 * (1 + t * t + 2 * t * sin(period / 12))
        assert abs(formula - left) < 1e-13
        np.testing.assert_allclose(
            c.predict(period, g, chi), [left, abs(v[2]) ** 2], rtol=0, atol=1e-13
        )


def test_same_order_extra_wait():
    _, _, data = c.charts(False)
    cell, schedule = c.released(data["layouts"][0])
    # Preserve every contact on the original ten. Add a blank comparison
    # after the first sweep. No terminal detector at the intermediate visit.
    v = cell.evolve(len(schedule))
    v *= np.exp(-1j * cell.electric)
    for i, n in enumerate((1, 3)):
        word = tuple(5 if j == (c.A, c.C)[i] else 0 for j in range(10))
        p = cell.distribution(n, v)[word]
        expected = c.predict(6, pi / 4, 1 / 108)[i]
        assert abs(p - expected) < 1e-13
