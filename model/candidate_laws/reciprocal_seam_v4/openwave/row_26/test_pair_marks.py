"""Six terminal signs, a sharp colour subdivision and one spectator."""

from itertools import combinations, permutations

import numpy as np

from . import stationary_pair as s
from . import word_angles as w

ODD = s.t.reg.f.sign_basis()[-3:]


def signed_triple():
    columns = np.zeros((3, 3, 3), dtype=np.int64)
    for j, k, k3 in permutations(range(3)):
        columns[j, k, k3] = (k - j) * (k3 - j) * (k3 - k) // 2
    return columns.ravel()


def test_three_colour_charts():
    ref, _, (a, _), _ = s.t.j.prepare()
    psi = s.launch()[0]
    cycle = np.kron(np.roll(np.eye(3), 1, axis=0), np.roll(np.eye(3), 1, axis=0))
    excess = np.array([0, 0, 1, 2, 1, 2, 0, 0]) / 6
    for side in range(2):
        if side:
            psi, ref = [(a @ p @ a.conj().T)[np.ix_(s.R, s.R)] for p in (psi, ref)]
        diff = s.t.pairs(psi) - s.t.pairs(ref)
        raw = ODD @ diff @ ODD.T
        assert abs(raw[0, 2, 2] + 1 / 90) < 1e-13
        powers = [np.linalg.matrix_power(cycle, i) for i in range(3)]
        avg = sum(ODD @ c @ diff @ c.T @ ODD.T for c in powers) / 3
        assert abs(avg - excess[:, None, None] * np.eye(3) / 3).max() < 1e-13


def test_alternating_probabilities_exact():
    # Project the middle triple using the six-term unnormalised alternating vector.
    z = np.kron(
        np.eye(3, dtype=int), np.kron(signed_triple()[None], np.eye(3, dtype=int))
    )
    assert np.array_equal(z @ z.T, 6 * np.eye(9))
    _, x, y = s.t.sb.score_clock.launches()
    u, v = z @ (6 * x - 5 * y), z @ y
    assert 18 * (u @ u + 11 * (v @ v)) == 5 * 36 * 20 * 6
    kernel = s.t.j.kernel()
    den = s.t.j.DEN
    assert np.array_equal(kernel.real, kernel.real.astype(np.int64))
    ref = den * np.eye(243, dtype=int) + kernel.real.astype(np.int64)
    assert 27 * np.trace(z @ ref @ z.T) == 243 * den * 6


def test_local_odd_and_remote_repeat():
    # Codify only answers from a pair and a single independent colour reader.
    angles = list(w.frame())
    repeat = np.zeros((27, 27), complex)
    for start in range(0, 12, 3):
        rays = [x for x, _ in angles[start : start + 3]]
        for x, y in combinations(rays, 2):
            pair = (np.kron(x, y) - np.kron(y, x)) / np.sqrt(2)
            repeat += np.kron(w.project(pair), w.project(x) + w.project(y)) / 4
    alt = signed_triple()
    odd = np.kron(ODD.T @ ODD, np.eye(3))
    target = 3 * (odd - np.outer(alt, alt) / 6) / 4
    assert abs(repeat - target).max() < 1e-13
    turn = np.kron(np.eye(3), np.eye(9) - (1 + 1j) * w.P)
    for rho, expected in [(s.launch()[0], 1 / 6), (s.t.j.prepare()[0], 2 / 9)]:
        triple = s.t.c.m.t.src.o.region(rho, 1, 3)
        trial = turn @ triple @ turn.conj().T
        assert abs(np.vdot(repeat, trial) - expected) < 1e-13
