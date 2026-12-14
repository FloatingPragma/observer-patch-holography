"""Direct local records, gap assignment, signed transfer and clock aliases."""

from itertools import permutations
import json

import numpy as np
from scipy.linalg import schur

from . import word_beat as m
from ..row_26.history_check import compare

REC = json.loads(m.OUT.read_bytes())


def test_records():
    compare(m.read(), REC, ("equal", "lines"))
    f, cases = m.trials()
    for h, n in enumerate(REC["checks"]):
        power = np.linalg.matrix_power(f, n)
        for name, rho in cases.items():
            raw = np.zeros((2, 2))
            for i, sign in enumerate(m.pair_beat.signs()):
                for outcome in [-1, 1]:
                    k = np.sqrt((1 + outcome * m.EPS * sign) / 2)
                    moved = power @ (k[:, None] * rho * k) @ power.conj().T
                    for j, d in enumerate(m.pair_beat.signs()):
                        raw[i, j] += moved.diagonal().real[d == outcome].sum()
            expected = np.array(REC["arms"][name]["equal"][h]) / m.UNIT
            assert abs(expected - raw).max() < 1e-10


def test_transfer_channels():
    # The sum-zero standard representation and its alternating square.
    ip = norm = 0
    for p in permutations(range(5)):
        c = sum(i == k for i, k in enumerate(p)) - 1
        square = sum(i == p[k] for i, k in enumerate(p)) - 1
        wedge = (c * c - square) // 2
        norm += wedge * wedge
        ip += wedge * c * c
    assert norm == ip == 120
    z = m.bank()
    marker = [8, 6, 3, 1]
    a, b = m.ALPHA, m.BETA
    assert (
        abs(z[marker] - np.exp(-1j * np.array([a, b, np.pi - b, np.pi - a]))).max()
        < 1e-10
    )
    # Every primary gap is uniform-to-marker or marker-to-wedge.
    for j, omega in zip([8, 1, 6], m.ANGLES, strict=False):
        expected = {(9, j)}
        for k in marker:
            if k != j:
                others = np.nonzero(abs(z - z[k] * z[j]) < 1e-10)[0]
                assert len(others) > 0 and min(others) >= 10 and max(others) < 16
                expected.update((k, int(idx)) for idx in others)
        d = abs(np.angle(z[:, None] * z[None, :].conj() * np.exp(-1j * omega)))
        assert set(map(tuple, np.argwhere(d < 1e-9))) == expected
    # Independent check of the entire transition block including degeneracies.
    f, _ = m.trials()
    t, U = schur(f, output="complex")
    a, b = [U.conj().T @ (s[:, None] * U) for s in m.pair_beat.signs()]
    q = t.diagonal()
    for w in m.ANGLES[:3]:
        ratio = (1 + 1j) * np.exp(1j * w) - 1j
        mask = abs(q[:, None] / q[None, :] - np.exp(1j * w)) < 1e-8
        assert np.linalg.norm(a[mask]) > 0.1
        assert np.linalg.norm(b[mask] - ratio.conjugate() * a[mask]) < 1e-11


def test_resolved_and_failed_lines():
    # Traced probabilities have time origins aligned at the first A contact.
    z = m.bank()
    for omega in m.ANGLES:
        w = m.delays(omega)
        assert np.all(w >= 0) and abs(w.sum() - 1) < 1e-12
        n = np.arange(len(w)) - len(w) // 2
        d = np.angle(z[:, None] * z[None, :].conj() * np.exp(-1j * omega)).ravel()
        assert abs(np.cos(np.outer(d[abs(d) > 0.003], n)) @ w).max() < 3e-7
    error = 0.000081
    assert 4 * 1e-6 / m.EPS + 2 * 524 * 6e-10 + 1e-8 < error
    for panel in REC["arms"].values():
        signals = np.array(panel["lines"]) / m.UNIT
        for (a, b, x, y), angle in zip(signals[:3], m.ANGLES[:3], strict=True):
            r = (1 + 1j) * np.exp(1j * angle) - 1j
            assert min(a, b) - error > 0.0083 and abs(x + 1j * y) - error > 0.014
            assert abs((x + 1j * y) - a * r) < 1e-9
            assert abs(b - a * abs(r) ** 2) < 1e-9
            # Deliberately exchanging the two cross directions keeps all powers.
            assert abs(x - 1j * y - a * r) - error * (1 + abs(r)) > 0.016
        a, b, x, y = signals[3]
        assert (a - error) * (b - error) - (abs(x + 1j * y) + error) ** 2 > 0.0012


def test_unresolved_winding_control():
    # A single line could disguise a positive factor above 1.01 by unequal lifts.
    x = m.ALPHA / np.pi
    r = (x + 102) / (x + 100)
    assert r > 1.01
    # With unrestricted windings, a ratio near TWO reproduces every station
    # phase to better than 4e-8 rad by changing to another branch.
    q = 10**8
    for angle in m.ANGLES[:3]:
        a = angle / np.pi
        n = round(q - (q + 1) * a / 2)
        k = 2 * n + 1
        residual = abs(2 * n + (q + 1) * a - 2 * q * (k - 2 * n)) * np.pi / q
        assert residual < 4e-8


def test_finite_unfolding():
    # Station phases calibrated within .0001 rad plus 2e-9 enclosure slack.
    unit = 10**10
    error = 1000020
    rings = []
    for angle in (m.ALPHA, np.pi - m.ALPHA):
        lifts = [abs(round(unit * (angle + 2 * np.pi * k))) for k in range(-10, 11)]
        intervals = []
        for p in lifts:
            for q in lifts:
                intervals.append((p - error, q + error, p + error, q - error, p == q))
        rings.append(intervals)
    for a, b, c, d, s in rings[0]:
        for e, f, g, h, t in rings[1]:
            if a * h <= b * g and e * d <= f * c:
                assert s and t
                assert g * 10**6 < h * 1000072
                assert f * 10**6 < e * 1000072
