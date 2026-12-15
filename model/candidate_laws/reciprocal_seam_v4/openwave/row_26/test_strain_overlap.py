"""Local gate identities and independent whole-guide checks for strain_overlap."""

from itertools import product
import json

import numpy as np
from scipy.linalg import expm, logm

from . import joint_regions
from . import strain_overlap as w
from . import test_pair_pressure as guide

EYE = np.eye(27)
WORDS = np.arange(27).reshape((3,) * 3)
A, B, C = [
    (EYE - EYE[WORDS.swapaxes(i, j).ravel()]) / 2 for i, j in [(0, 1), (1, 2), (0, 2)]
]
U, V, T = [EYE - (1 + 1j) * p for p in (A, B, C)]


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-13, rtol=0)


def product_derivative(links):
    # Differentiate all active factors, in units of pi/2 at unit duration.
    u = EYE
    du = EYE * 0
    for p in links:
        t = EYE - (1 + 1j) * p
        u = t @ u
        du = t @ du - 1j * p @ u
    return u, 1j * u.conj().T @ du


def test_only_shortest_words_and_excess_derivatives():
    found = []
    for length in range(6):
        for word in product((0, 1), repeat=length):
            gate = EYE
            for j in word:
                gate = (U, V)[j] @ gate
            if np.array_equal(gate, T):
                found.append(word)
    assert found == [(0, 0, 1, 0, 0), (1, 1, 0, 1, 1)]
    values = []
    for a, b in ((A, B), (B, A)):
        live, work = product_derivative([a, a, b, a, a])
        held, base = product_derivative([a] * 4)
        turn = EYE - (1 + 1j) * a
        score = a + 2 * turn.conj().T @ b @ turn
        assert np.array_equal(live, T) and np.array_equal(held, EYE)
        assert np.array_equal(work - base, score - 2 * a)
        assert np.array_equal(work - base, C + 2 * (T.conj().T @ a @ T - a))
        values.append(work - base)
    assert np.array_equal(sum(values), 2 * C)
    # Odd-only work can be negative on an oriented input.
    close(
        np.linalg.eigvalsh(values[0])[[0, -1]],
        [(1 - np.sqrt(7)) / 2, (1 + np.sqrt(7)) / 2],
    )


def test_two_distinct_modular_normalizations():
    # Reduce the normalized triple directly and build its gap operator.
    mixed = (A + B + C) / 1.5
    alt = mixed @ (mixed - EYE) / 2
    sym = EYE - mixed + alt
    other = mixed - 2 * alt
    x = (6 + 16 * np.sqrt(6)) / 75
    for triple, den, common in (
        (sym + other / 2 + alt / 4, 10 + 16 / 2 + 1 / 4, False),
        (EYE + 2.7 * x * sym, 27 * (1 + x), True),
    ):
        rho = triple / den
        pair = np.trace(rho.reshape(9, 3, 9, 3), axis1=1, axis2=3)
        close(np.trace(rho), 1)
        p = np.linalg.eigvalsh(pair)
        s = np.log(p[-1] / p[0])
        beta = s if common else 2 * np.log(2) / 3
        gap = (
            -logm(rho) / beta
            + (np.kron(logm(pair), np.eye(3)) + np.kron(np.eye(3), logm(pair))) / s
        )
        gap -= gap[0, 0] * EYE
        close(gap, C - 1.5 * alt if common else C)
        transition = expm(-0.5j * np.pi * gap)
        close(abs(transition[5, 7]) ** 2, (2 + np.sqrt(2)) / 36 if common else 0)
        if not common:
            close(rho, joint_regions.prepare(3))
            close(pair, joint_regions.prepare(2))
            close(transition, T)


def test_every_colour_and_both_layer_origins():
    for a, b, u, h in ((1, 2, guide.A, 1), (2, 1, guide.B, 0)):
        q, _, _, k, d = guide.scores(h)
        later = guide.scores(1 - h)[0][2]
        pressure = (k[2] + k[3]) / 2
        exposure = guide.ZERO
        path = guide.IDENTITY
        for edge in [a, a, b, a, a]:
            exposure = exposure + guide.adj(path) @ guide.P[edge] @ path
            path = guide.T[edge] @ path
        change = exposure - 4 * guide.P[a]
        assert not (change + 2 * d[2] - q[2]).count_nonzero()
        assert not (
            pressure - change - (guide.adj(u) @ later @ u - q[2]) / 2
        ).count_nonzero()


def test_receipt_without_reusing_match_inversion():
    receipt = json.loads(w.OUT.read_bytes())
    assert receipt == w.report()
    trials = receipt["trials"]
    unit = receipt["denominator"]
    for name, z in w.launches():
        arm = trials[name]
        for h, route in zip((1, 0), arm["routes"], strict=True):
            direct, _, _, face, _ = guide.scores(h)
            close(np.vdot(z, direct[2] @ z), route["q"] / unit)
            close(np.vdot(z, ((face[2] + face[3]) / 2) @ z), route["pressure"] / unit)
        t = guide.T[1] @ guide.T[1] @ guide.T[2] @ guide.T[1] @ guide.T[1]
        total = sum(guide.scores(1)[0])
        close(
            [np.vdot(x, total @ x) for x in (z, t @ z)],
            np.array(arm["restored_Q_A"]) / unit,
        )
    minus = trials["minus"]["routes"][0]
    assert minus["excess"] == unit and minus["pressure"] == unit / 2
