"""A native material standard and a conditional comparison across a field interval."""

from fractions import Fraction as F
from math import acos, asin, cos, pi, sin, sqrt

import numpy as np
import pytest

from ...dynamics import RATE, Sector
from ..row_26 import q_load, q_release


def test_bk_access_and_phase_controls():
    p, h, panel, ids = q_release.apparatus()
    b, k = h["B"], h["K"]
    rows = {r[0]: r[1:4] for r in p.reg["local_rows"]}
    assert (b, k) == (1597177784, 1597177787)
    assert set(rows[b]) == {h["A"], h["C"], k} and b in rows[k]
    assert [2, 8, 8, 10, 41] in p.reg["edges"]
    for i, qb in zip(ids, (1, 1, -3, -3), strict=True):
        field = q_release.sharp(h, panel, i, False)
        assert [sum(field[t, j] for j in rows[t]) for t in (b, k)] == [qb, 1]
    assert q_release.NAMES[0] == "AD"
    field = q_release.sharp(h, panel, ids[0], False)
    assert field[b, k] == -2
    assert Sector([(b, k)], {b: 1, k: 1}, [-2]).words == ((1, 1),)
    assert Sector([(b, k)], {b: 5, k: 2}, [-2]).fluxes == ((-2,), (2,))
    q = tuple(p.reg["panels"]["Q"]["tap"])
    # First signed field means. Only the sharp unpulsed arm is used for a
    # subsequent parked material visit. Means are not sharp handoffs.
    for sign in (-1, 0, 1):
        state = q_load.kick(p.chart, field, [(panel.edges[1], F(sign, 6))])
        e, _ = q_release.fb.step(p.chart, state)
        assert (e[q], e[b, k]) == (F(-sign, 2), -1 - sign)
    for flux in (-2, -1):
        s = Sector([(b, k)], {b: 1, k: 2}, [flux])
        assert s.words == ((1, 2), (2, 1)) and s.fluxes == ((flux,), (flux,))
        assert s.exterior == (1 - flux, 1 + flux)
        expected = flux**2 / 108 * np.eye(2) + RATE * np.array([[1, -1], [-1, 1]])
        np.testing.assert_allclose(s.hamiltonian, expected, atol=1e-15, rtol=0)
        assert abs(s.evolve(1)[1]) ** 2 == pytest.approx(0.5, abs=1e-14)
        # A known extra visit reads the sign using B alone. Conjugation
        # leaves the first reading invariant and reverses the second.
        for phase in (RATE, 3 * RATE, 5 * RATE, 0.38):
            v = np.array([cos(phase), 1j * sin(phase)])
            plus = abs(s.evolve(1, v)[1]) ** 2
            assert 2 * plus - 1 == pytest.approx(sin(2 * phase), abs=1e-14)
            assert abs(s.evolve(1, v.conj())[1]) ** 2 == pytest.approx(
                1 - plus, abs=1e-14
            )


def test_short_branch_power_and_alias():
    z = F(130, 171)
    floor = acos(1 - z / 2) / sqrt(z - z**2 / 4)
    assert RATE == pi / 4
    assert 0.61653224 < sin(RATE * floor) ** 2 < 0.61653225
    assert 0.60600355 < sin(RATE * 1.136) ** 2 < 0.60600356
    assert asin(sqrt(0.501)) / asin(sqrt(0.499)) / 0.99 < 1.01268

    # The two actual terminal probabilities for a given clock exposure.
    def read(lam, rho=1):
        return [sin(RATE * (lam * rho + extra)) ** 2 for extra in (0, 1)]

    assert read(3) == pytest.approx([0.5, 0.0], abs=1e-14)
    for same in (read(1), read(5), read(floor, 1 / floor)):
        assert same == pytest.approx([0.5, 1.0], abs=1e-14)


def test_shared_half_event_and_winding_control():
    def record(turn, x):
        phase = turn * x
        p, extra = sin(phase) ** 2, sin(phase + RATE) ** 2
        return (1 - 2 * p) + 1j * (2 * extra - 1)

    def triple(turn, stop):
        return np.array([record(turn, x) for x in (0, stop, 1)])

    reference = triple(RATE, 0.5)
    for stop in (1 / 18, 0.5, 17 / 18):
        np.testing.assert_allclose(
            triple(9 * RATE, stop), reference, rtol=0, atol=1e-14
        )
    gain = 0.9 * np.exp(0.37j)
    for stop in (0.4, 0.5, 0.6):
        a, b, c = gain * triple(pi / 3, stop)
        defect = np.angle(b**2 / (a * c))
        assert defect == pytest.approx(4 * pi / 3 * (stop - 0.5), abs=1e-14)
    error = (0.001 + 4 * asin(2 * sqrt(2) * 0.0003 / 0.9)) / pi
    assert error < 0.00152
    assert 2 * (12 * error + 0.005) < 4.95711 - 4.90871
    assert 9 * (0.5 + error) < 4.514 < 4.64125 - 12 * error - 0.01
