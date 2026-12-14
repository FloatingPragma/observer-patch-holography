"""Every first answer contributes to a two-end readout of the B-origin score."""

from fractions import Fraction as F
from itertools import product

import numpy as np

from . import one_visit as guide


ONE = np.eye(3)
PAIR = np.eye(9)
SWAP = PAIR[np.arange(9).reshape(3, 3).T.ravel()]
TURN = (PAIR + 1j * SWAP) / (1 + 1j)
BASES = list(guide.bases())


def close(x, y):
    np.testing.assert_allclose(x, y, atol=6e-14, rtol=0)


def endpoint():
    """All 12 launch rays, three first replies, three final blanks and 12 last rays.

    The input order is outside neighbour then inner colour. The first central
    turn is applied separately. Keep both the raw and weighted last effects.
    """
    bare = np.zeros((4, 4, 3, 9, 9), complex)
    weighted = np.zeros_like(bare)
    side = np.zeros_like(bare[:, :, 0])
    excluded = np.zeros((9, 9), complex)
    for i, basis in enumerate(BASES):
        for x, tag in enumerate(basis.T):
            v = np.kron(TURN, ONE) @ np.kron(tag[:, None], PAIR)
            for y, answer in enumerate(basis.T):
                w = 1 / 5 if x == y else 13 / 5
                rest = np.kron(answer.conj()[None, :], PAIR) @ v
                for k, blank in enumerate(basis.T):
                    flight = np.kron(TURN, ONE) @ np.kron(blank[:, None], TURN) @ rest
                    for j, last in enumerate(BASES):
                        m = (last.conj().T @ flight.reshape(3, -1)).reshape(3, 9, 9)
                        effect = m.conj().transpose(0, 2, 1) @ m
                        # Factors 1/3 for tag and 1/3 for the second blank.
                        bare[i, j] += effect / 9
                        weighted[i, j] += w * effect / 9
                        score = 4 * abs(last.conj().T @ answer) ** 2 - 1
                        side[i, j] += np.einsum("k,kij->ij", score, effect) / 9
                        if i == j and k != x:
                            excluded += effect[y] / 24
    for q in (bare, weighted):
        close(q.sum(axis=2), np.broadcast_to(PAIR, q[:, :, 0].shape))
    close(side.trace(axis1=-2, axis2=-1) / 9, 1 / 3)
    # In a tracial input, z remains uniform even at fixed first and last
    # bases after weighting, with the private tag draw pooled.
    close(weighted.trace(axis1=-2, axis2=-1) / 9, 1 / 3)
    return bare.mean(axis=0), weighted.mean(axis=0), side.mean(axis=(0, 1)), excluded


def joint_match(table):
    # The two first bases are independent. The final basis is common.
    return sum(np.kron(v, SWAP @ v @ SWAP) for v in table.reshape(-1, 9, 9)) / 4


def test_all_attempts():
    bare, weighted, h, excluded = endpoint()
    p = (PAIR - SWAP) / 2
    close(h, (19 * PAIR - 9 * p) / 48)
    close(excluded, (5 * PAIR - 3 * p) / 16)
    for j, basis in enumerate(BASES):
        for z, ray in enumerate(basis.T):
            close(weighted[j, z], (PAIR + np.kron(ONE, np.outer(ray, ray.conj()))) / 4)

    eye = np.eye(81)
    p12, p23, p34 = np.kron(p, PAIR), np.kron(ONE, np.kron(p, ONE)), np.kron(PAIR, p)
    gate = np.kron(ONE, np.kron(TURN, ONE))
    c = joint_match(weighted)
    close(c, eye / 3 + (eye - 3 * p23) / 96)
    y = (
        c
        - eye / 3
        + (np.kron(h, PAIR) + np.kron(PAIR, SWAP @ h @ SWAP) - 2 * eye / 3) / 6
    )
    q_direct = 2 * (p23 + gate.conj().T @ (p12 + p34) @ gate)
    close(gate.conj().T @ (2 * eye - 64 * y) @ gate, q_direct)

    # Four inner colours 1,2,2,1. Ignoring the weights gives a plausible
    # false odd rate and a different total. The central turn fixes this word.
    i = np.ravel_multi_index((0, 1, 1, 0), (3,) * 4)
    wrong = joint_match(bare)
    close(c[i, i], 11 / 32)
    close(wrong[i, i], 1 / 3 + 1 / 128)
    close(q_direct[i, i], 2)
    close(2 - 64 * (y + wrong - c)[i, i], 13 / 6)


def test_binary_record():
    # Cover even combinations of answers that may not co-occur.
    weights = [F(1, 5), F(13, 5)]
    sides = [-1, F(1, 3), 3]
    rates = []
    for a, b, c, h, k in product(weights, weights, [0, 1], sides, sides):
        y = a * b * (c - F(1, 3)) + (h + k - F(2, 3)) / 6
        rates.append(F(1, 3) + y / 9)
    assert (min(rates), max(rates)) == (F(68, 2025), F(1889, 2025))
    assert F(-1, 3) / 64 / 9 == -F(1, 1728)
