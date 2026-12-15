"""Independent two-line prediction and a four-path price from the recorded rates."""

from itertools import product
import json
from math import asin, pi, sqrt

import numpy as np

from . import mutual_price as m

DATA = json.loads(m.OUT.read_bytes())
GAPS = json.loads((m.OUT.parent.parent / "row_02/charged_pair/gap.json").read_bytes())
CLOCK = {p["field"]: np.array(p["reading"]["clock_gap"]) for p in GAPS["panels"]}
N = np.array(DATA["stops"])


def test_native():
    assert json.loads(json.dumps(m.read())) == DATA
    # At fixed path the altered price has no effect on the lower orbit.
    # On shorter paths only A sees that cut. Its phase must cancel.
    for f, length in product((0, -1), m.ROUTES):
        h = m.chamber(f, length)
        for j, (a, b) in enumerate(product(range(2), repeat=2)):
            # Rebuild every price directly from the two probe positions.
            left, right = m.ROUTES[length]
            d = []
            for lower in (4, 5):
                word = np.zeros(10)
                word[[9 * a, right if b else left, 2 if f == 0 else 6]] = 1
                word[lower] = -3
                d.append(sum(np.cumsum(word) ** 2) / 108)
            expected = np.diag(d) + pi / 4 * np.array([[1, -1], [-1, 1]])
            np.testing.assert_allclose(h[j], expected, atol=1e-14, rtol=0)


def infer(z):
    """Only counts one and two. The equal mixture fixes each phase origin."""
    y = z[:2, :, 0] * np.exp(-1j * np.angle(z[:2, :, 2]))
    d = y[1, 2] - y[0, 2] ** 2
    assert abs(d) > 0.00249
    w0 = -np.angle(-d) / 2
    v = y[0] * np.exp(1j * w0)
    w = np.arccos(v.real)
    assert 0.785 < w0 < 0.787 and np.all((0.785 < w) & (w < 0.787))
    return w0, w, v.imag / np.sin(w)


def test_clock_transfer_and_future_stops():
    delta = (CLOCK[0].mean() - CLOCK[-1].mean()) / 2
    for panel in DATA["panels"]:
        f = panel["field"]
        z, k = m.analyse(panel["rates"])
        assert np.min(abs(z)) > 0.876
        base, w, gamma = infer(z)
        assert abs(w[2] - sum(w[:2]) + base - delta) < 1e-9
        assert (
            np.max(
                abs(
                    2 * (np.r_[base, w] - pi / 4)
                    - [CLOCK[f - j].mean() for j in (0, 1, 1, 2)]
                )
            )
            < 1e-8
        )
        # Held times forecast from two early stops, with no guide parameters.
        angle = N[:, None] * w
        y = np.exp(-1j * N[:, None] * base) * (
            np.cos(angle) + 1j * gamma * np.sin(angle)
        )
        predicted = y[:, 2] / (y[:, 0] * y[:, 1])
        np.testing.assert_allclose(
            np.angle(k[:, 0] / k[:, 2]), np.angle(predicted), atol=1e-8, rtol=0
        )
        # Independent forecast using only the other guide's charge clocks
        # and a neutral contact. No same-guide response calibration.
        for i, j in enumerate((1, 1, 2)):
            for g, gap0, gapj in product(
                (0.78539810, 0.78539822), CLOCK[f], CLOCK[f - j]
            ):
                a, b = g + gap0 / 2, g + gapj / 2
                d0 = np.sign(2 * f + 3) * np.sqrt(gap0 * (g + gap0 / 4))
                dj = np.sign(2 * (f - j) + 3) * np.sqrt(gapj * (g + gapj / 4))
                c = (g * g + d0 * dj) / (a * b)
                expected = np.exp(-1j * N * a) * (
                    np.cos(N * b) + 1j * c * np.sin(N * b)
                )
                # Use the measured mixed phase for this placement only.
                actual = z[:, i, 0] * np.exp(-1j * np.angle(z[:, i, 2]))
                assert max(abs(actual - expected)) < 2.5e-7


def test_resolution():
    # Across the calibration intervals, x = |d|/g and beta = gap / g
    # have x^2=beta+beta^2/4. Signs are fixed independently by the writes.
    for endpoints in CLOCK.values():
        gap = sorted(endpoints)
        assert gap[1] - gap[0] < 1.2e-10
        lo, hi = gap[0] / 0.78539822, gap[1] / 0.78539810
        x = [sqrt(t + t * t / 4) for t in (lo, hi)]
        assert x[1] - x[0] < 1.5e-8
        assert x[1] < 0.0531
    # One strong and one weak detuning, or two weak ones.
    assert (0.0531 + 0.0177) ** 2 / 4 < 0.0013
    assert 512 * (1.2e-10 + 2 * 0.0013 * 1.201e-7) + 4e-9 < 2.5e-7
    eps = 1e-10
    assert 2 * sqrt(2) * eps + asin(2 * sqrt(2) * eps / 0.876) < 6.1 * eps
    assert asin(19 * eps / 0.00249) / 2 < 3900 * eps
    assert (3900 + 6.1) / 0.70 < 5600
    assert (3900 + 3 * 5600) * eps < 2.1e-6


def test_link_slope_at_fixed_and_changed_price():
    panels = {
        (p["field"], p["overlap"], p["changed"]): m.analyse(p["rates"])[1]
        for p in DATA["panels"]
    }
    for f in (0, -1):
        for changed in (False, True):
            x, y, z = [panels[f, i, changed] for i in (4, 5, 7)]
            error = np.angle(z * x**2 / y**3)
            np.testing.assert_allclose(
                error,
                -m.EXTRA * changed * N[:, None] * np.ones((1, 3)),
                atol=4e-11,
                rtol=0,
            )
            # The 4 and 5 readings always give the same slope in all three arms.
            for L, p in ((4, x), (5, y)):
                assert np.max(abs(np.angle(p / panels[f, L, False]))) < 1e-11
            np.testing.assert_allclose(
                np.angle(y / x * np.exp(1j * N[:, None] / 54)), 0, atol=1e-11, rtol=0
            )
    eps = 1e-8
    one = asin(2 * np.sqrt(2) * eps / 0.876)
    assert 18 * one < 6e-7
