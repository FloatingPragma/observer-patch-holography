"""An enlarged oscillator realization, tested against the registered whole-step map."""

from fractions import Fraction as F
from math import acos, cos, pi, sin, sqrt

import numpy as np
from flint import arb, ctx
from scipy.linalg import expm

from . import q_seven

SCALE = 4 / 3


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=0)


def lift(x, turns=1):
    theta = acos(1 - x / 2)
    p = (SCALE * sin(theta) - theta) / (2 * pi * turns)
    assert 0 < p < 1
    lo = np.array([sqrt(1 - p), -sqrt(p)])
    hi = np.array([sqrt(p), sqrt(1 - p)])
    return (
        theta,
        p,
        theta * np.outer(lo, lo) + (theta + 2 * pi * turns) * np.outer(hi, hi),
    )


def test_steps_and_costs():
    for x in (0.01, 0.4, 0.8, 4 / 3):
        theta, p, H = lift(x)
        assert np.linalg.eigvalsh(H)[0] > 0
        close(H[0, 0], SCALE * sin(theta))
        close(expm(-1j * H), np.eye(2) * np.exp(-1j * theta))
        half = expm(-0.5j * H)
        close(half[0, 0], (1 - 2 * p) * np.exp(-0.5j * theta))
        close(abs(half[1, 0]) ** 2, 4 * p * (1 - p))
        # Put the real electric and magnetic variables into canonical units.
        s, r = sqrt(x), sqrt(1 - x / 4)
        W = np.array([[r, 0], [-s / 2, 1]]) / sqrt(54 * s * r)
        J = np.array([[0, 1], [-1, 0]])
        close(54 * s * W @ J @ W.T, J)
        close(sin(theta) * W.T @ W, np.array([[1, -s / 2], [-s / 2, 1]]) / 54)
        T = np.array([[1 - x, s], [-s, 1]])
        close(W @ T, (cos(theta) * np.eye(2) + sin(theta) * J) @ W)
        assert np.linalg.norm(expm(H[0, 0] * J) @ W - W @ T) > 1e-4


def test_higher_turn_on_a_finer_grid():
    for turns in (2, 3, 7):
        theta, p, H = lift(0.73, turns)
        close(H[0, 0], SCALE * sin(theta))
        close(p * turns, lift(0.73)[1])
        for j in range(1, turns + 1):
            close(
                expm(-1j * j * H / turns), np.eye(2) * np.exp(-1j * j * theta / turns)
            )


def test_vacuum_phase_in_every_checked_number_block():
    # In each fixed total-number block these are the full matrices, no cutoff
    # correction to the bosonic exchange coefficients at either boundary.
    theta, _, H = lift(0.73)
    for n in range(7):
        i = np.arange(n + 1)
        gen = np.diag(H[0, 0] * i + H[1, 1] * (n - i) + theta / 2)
        cross = H[0, 1] * np.sqrt(i[1:] * (n + 1 - i[1:]))
        gen += np.diag(cross, 1) + np.diag(cross, -1)
        U = expm(-1j * gen)
        close(U, np.exp(-1j * theta * (n + 0.5)) * np.eye(n + 1))
        # Ancilla vacuum is i=n. The physical-only phase acts even
        # when a coherent reference compares the active arm with idle.
        close(U[-1, -1], np.exp(-1j * theta * (n + 0.5)))
        close(gen[-1, -1] - theta / 2, SCALE * sin(theta) * n)
        # Weyl ordering both lifted oscillators without the scalar correction
        # gives a different branch phase.
        assert abs(U[-1, -1] * (np.exp(-1j * (theta / 2 + pi)) - 1)) > 1.8


def test_half_interval_bounds():
    k = q_seven.readings()[-1]
    m0, m1, m2 = k[0], 2 * k[0] - k[1], 5 * k[0] - 4 * k[1] + k[2]
    assert (m0, m1, m2) == (9, F(19, 3), F(130, 27))
    with ctx.workprec(128):
        root = (arb(4) / 3).sqrt()
        p2 = (arb(7).sqrt() / 3 - (arb(3) / 4).acos()) / arb.pi()
        assert p2 < arb(".052")
        assert (1 - p2) * 9 / 2 * (1 + arb(19) / 216) > arb("4.64125")
        gap = (arb(49) / 54) / (2 * arb.pi() * root)
        assert gap > arb(".12506")
        assert (arb(9) / 2) * (
            1 + arb(19) / 36 * ((arb(3) / 2).sqrt() - 1)
        ) - gap < arb("4.90870")
        assert (arb(9) / 2) / (1 - arb(19) / 108).sqrt() > arb("4.95711")
    # An extremal scalar fit is one example, not the actual hidden spectrum.
    data = q_seven.certificate(k)
    principal, lifted, recovered = 0.0, 0.0, np.zeros(8)
    for z, weight in zip(data["positive_nodes"], data["masses"], strict=True):
        theta, _, H = lift(z / q_seven.UNIT)
        w = weight / (q_seven.UNIT * sin(theta))
        principal += w * sin(theta / 2)
        lifted -= w * expm(-0.5j * H)[0, 0].imag
        for j in range(8):
            recovered[j] -= w * expm(-1j * (j + 1) * H)[0, 0].imag
    close(recovered, list(map(float, k)))
    assert 4.64125 < lifted < 4.90870
    assert principal > 4.95711
