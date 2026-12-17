"""Direct two-pulse clocks, registered launch controls and a bounded memory check."""

from itertools import product
from math import pi

import numpy as np
import pytest

from ...research.holography.common.settled.skytime import clock
from . import source_phase as p


def test_one_contact_and_conjugate_controls():
    sector = p.v5.Sector(p.LINK, {0: 4, 1: 0}, (0,))
    h = sector._generator((0,))
    price, basis = np.linalg.eigh(h)
    np.testing.assert_allclose(price, [0, pi / 2], atol=1e-14)
    right = np.diag([0, 1])
    current = 1j * (h @ right - right @ h)
    for s in (-1, 1):
        psi = np.array([1, s * 1j]) / np.sqrt(2)
        np.testing.assert_allclose(abs(basis.T @ psi) ** 2, [0.5, 0.5], atol=1e-14)
        assert np.vdot(psi, current @ psi) == pytest.approx(s * pi / 4, abs=1e-14)
        assert p.right((4, 0), 1, 1j * s) == pytest.approx((1 + s) / 2, abs=1e-14)
    assert p.right((4, 0), 1) == pytest.approx(0.5, abs=1e-14)
    for r in (1, 2):
        assert p.right((4, 4), r) == pytest.approx(1, abs=1e-14)
        assert p.right((0, 4), r) == pytest.approx(1 - r / 2, abs=1e-14)


def enumerate_two(r, c):
    """Actual counter on every two-attempt tape, with independent fair transfers."""
    prob = np.zeros(2)
    for s, t in product((-1, 1), repeat=2):
        # Probability of each pulse pair, and its own two native endpoint rates.
        law = (1 + c * s * t) / 4
        if not law:
            continue
        stay = []
        for sign in (s, t):
            hit = p.right((4, 0), 1, sign * 1j) / r
            stay.append(hit * p.right((4, 4), 1) + (1 - hit) * p.right((0, 4), 1))
        for x, y in product((0, 1), repeat=2):
            w = law * (stay[0] if x else 1 - stay[0]) * (stay[1] if y else 1 - stay[1])
            zz = np.array([[1, x], [1, y]], dtype=bool)
            for bits in product((0, 1), repeat=4):
                fair = np.array(bits, dtype=bool).reshape(2, 2)
                n = clock.ticks(zz, fair)[0]
                first = clock.ticks(zz[:1], fair[:1])[0]
                prob += w * np.array([first, n - first]) / 16
    return prob


def late_clock(r, c):
    """Propagate the tally difference for 80 blocks from zero, without a cutoff."""

    def step(mass, sign):
        hit = (1 + sign) / (2 * r)
        change = (1 - hit) / 2
        dist = (1 - change) * np.convolve(mass, [0.25, 0.5, 0.25])
        dist[len(dist) // 2] += change
        return dist

    mass = np.ones(1)
    for _ in range(80):
        first = 0.0
        after = np.zeros(len(mass) + 4)
        for s, t in product((-1, 1), repeat=2):
            weight = (1 + c * s * t) / 4
            mid = step(mass, s)
            first += weight * mid[len(mid) // 2]
            after += weight * step(mid, t)
        mass = after
    return (first + mass[len(mass) // 2]) / 2


def test_two_attempts_and_late_orders_on_the_measured_paths():
    data = p.report()
    assert data["paths"]["fork"]["sender"] == [1600534550, 1600534729]
    assert data["paths"]["guide"]["sender"] == [1557806147, 1557806144]
    for r in range(1, 9):
        values = []
        for c in p.MODES.values():
            a, b = p.moments(r, c)
            pred = p.prediction(r, c)
            np.testing.assert_allclose(
                enumerate_two(r, c),
                [1 - a / 2, pred["tick_second"]],
                atol=2e-14,
                rtol=0,
            )
            values.append(pred["relative_squared"])
            # The chance of no disagreement in the preceding 79 whole blocks.
            assert b**79 < 1e-15
            assert abs(late_clock(r, c) - pred["ticks_per_attempt"]) < 2e-14
            if c == 0:
                assert abs(values[-1] - pred["two_visit_empty"]) < 2e-14
        assert values[0] < values[1] < values[2]
