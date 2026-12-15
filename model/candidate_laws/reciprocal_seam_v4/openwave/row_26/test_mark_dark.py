"""Replay the two simultaneous probes and compare to the conserved current."""

import json
from itertools import product

import numpy as np

from ...dynamics import Sector
from . import mark_dark as m


def replay(mu, phase=1j):
    """Two clear launches with a possible 2 on either central pair."""
    n = 8
    labels = dict.fromkeys(range(n), 1)
    labels.update({0: 3, 4: 3})
    if mu is not None:
        labels[1] = 2
    edges = [(i, i + 1) for start in (0, 1) for i in range(start, n - 1, 2)]
    s = Sector(edges, labels, [0] * (n - 1))
    state = np.zeros(len(s.words), complex)
    for x, y in product((0, 3), repeat=2):
        for pos, weight in (
            [(None, 1)] if mu is None else zip((1, 2, 5, 6), mu, strict=True)
        ):
            word = [1] * n
            word[x] = word[4 + y] = 3
            if pos is not None:
                word[pos] = 2
            state[s.words.index(tuple(word))] = (
                weight * phase ** (int(x > 0) + int(y > 0)) / 2
            )
    p = s.distribution(2, state)
    return np.array(
        [
            sum(v for w, v in p.items() if (w[1] == 3) + (w[5] == 3) == count)
            for count in range(3)
        ]
    )


def test_simultaneous_and_phase_control():
    np.testing.assert_allclose(replay(None), [1, 0, 0], atol=2e-14)
    assert replay(None, -1j)[1] > 0.45
    for mu in ([1, 0, 0, 0], [1, 1, 1, 1], [1, -1, 1, -1], [1j, 0.3, 1, -0.2j]):
        mu = mu / np.linalg.norm(mu)
        predicted = (1 + np.linalg.norm(mu[::2] - mu[1::2]) ** 2) / 16
        np.testing.assert_allclose(
            replay(mu), [1 - predicted, predicted, 0], atol=2e-14
        )


def test_finite_price_and_signed_orientation():
    x = m.packet(960, 1 / 80)
    np.testing.assert_allclose(x, m.mark_echo.packet()[2], atol=3e-14)
    for packet in (x, x.T, x.conj()):
        b = np.linalg.norm(packet) ** 2
        swap = packet.copy()
        swap[:, 1:-1:2] = packet[:, 2::2]
        swap[:, 2::2] = packet[:, 1:-1:2]
        price = (b - np.vdot(packet, swap).real) / 2
        np.testing.assert_allclose(32 * m.detector(packet), b + 2 * price, atol=2e-14)
    f = np.eye(len(x), dtype=complex)
    for i in (0, 1):
        a = f[i : len(x) - i].reshape(-1, 2, len(x))
        a[:] = (a + 1j * a[:, ::-1]) / (1 + 1j)
    z = f @ x @ f.T
    assert -960 * np.vdot(x, z).imag > 27
    assert -960 * np.vdot(x.conj(), z.conj()).imag < 0
    assert abs(m.detector(x) - m.detector(x.conj())) < 1e-14


def test_spectral_blocks():
    # Direct two-band reduction, independent of the launch and envelope formula.
    for k in (0.11, 0.45, 1.2, 2.86, -2.8):
        a = (1 - 1j) / 2
        h = np.array([[0, np.exp(-1j * k)], [np.exp(1j * k), 0]])
        f = (a * np.eye(2) + a.conjugate() * h) @ (
            a * np.eye(2) + a.conjugate() * np.fliplr(np.eye(2))
        )
        u = (1 - np.cos(k)) / 2
        theta = np.arcsin(u)
        low = (f + np.exp(1j * theta) * np.eye(2)) / (2 * np.cos(theta))
        p = (1 - (1 - u) / np.cos(theta)) / 2
        np.testing.assert_allclose(low.sum() / 2, 1 - p, atol=2e-14)
        np.testing.assert_allclose(np.trace(low @ (np.eye(2) - h)) / 2, p, atol=2e-14)


def test_receipt_and_equal_occupancy():
    runs = m.report()["runs"]
    for x, y in zip(runs, json.loads(m.OUT.read_bytes())["runs"], strict=True):
        for key, val in x.items():
            np.testing.assert_allclose(val, y[key], rtol=2e-10, atol=3e-14)
    a, b = runs[3], runs[-1]
    np.testing.assert_allclose(a["dark_slopes"], b["dark_slopes"], atol=2e-14)
    assert a["ratio"] > 0.988 and b["contact"] > 1.99 * a["contact"]
