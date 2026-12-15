"""Check the record channel, local comparison and the independent delayed detector."""

from itertools import product
import json
from math import log

import numpy as np

from . import shared_pointer as w

DATA = json.loads(w.OUT.read_bytes())
UNIT = DATA["denominator"]
P = 17 / 73
DELTA = 11 / 146


def close(a, b, tol=4e-14):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0)


def two_pointers(sign, coherent):
    # Explicit controlled additions on two material trits and both meters.
    data = w.regions.prepare(2)
    blank = np.zeros(9)
    blank[[0, 5, 7]] = 1 / np.sqrt(3)
    meter = np.outer(blank, blank) if coherent else np.diag(blank**2)
    before = np.kron(data, meter)
    address = []
    for x, y, r, s in product(range(3), repeat=4):
        address.append(27 * x + 9 * y + 3 * ((r - x) % 3) + (s - sign * y) % 3)
    post = before[np.ix_(address, address)].reshape(9, 9, 9, 9)
    return np.trace(post, axis1=0, axis2=2).diagonal().reshape(3, 3), np.trace(
        post, axis1=1, axis2=3
    )


def test_identical_pointer_histograms_with_different_material_changes():
    for coherent in (True, False):
        rates = []
        for sign in (1, -1):
            raw, pair = two_pointers(sign, coherent)
            hist, pooled = w.pointer(
                w.regions.prepare(2),
                np.indices((3, 3)).reshape(2, 9),
                (0, 1),
                sign,
                coherent,
            )
            close(raw, hist)
            close(pooled, pair)
            close(raw.sum(0), 1 / 3)
            close(raw.sum(1), 1 / 3)
            hit = sum(raw[k, -k] for k in range(3))
            close(hit, 1 / 3 if sign == 1 else (1 - P) / 2)
            rates.append(
                (1 - np.trace(pair.reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)))
                / 2
            )
        close(rates[1] - rates[0], DELTA if coherent else 0)


def test_every_pair_and_every_entropy_prediction():
    assert len(DATA["trials"]) == 15
    for pair, row in zip(w.PAIRS, DATA["trials"], strict=True):
        assert list(pair) == row["sites"]
        left, right = pair

        def diff(key):
            return (np.array(row["difference"][key]) - row["sum"][key]) / UNIT

        # Direct counts of which readings include both participants.
        support = np.array([j <= left and right <= j + 2 for j in range(4)])
        ends = int(pair in [(0, 1), (4, 5)])
        close(
            diff("matches")[0],
            [-DELTA / 2 if pair == (j, j + 1) else 0 for j in range(5)],
            1e-9,
        )
        sectors = diff("triple_sectors")
        close(
            sectors @ np.array([0, log(2), 2 * log(2)]),
            support * DELTA * (2 * log(2) / 3),
            3e-9,
        )
        expected = DELTA * (sum(support) + 2 * ends)
        close(diff("total_score"), expected, 1e-9)
        close(w.score(diff("matches")) - w.score(np.zeros((3, 5))), expected, 4e-8)


def test_initial_local_blindness_and_held_receiver():
    # The 291,481 pair leaves all adjacent lists matched at the initial stop.
    rho = w.regions.prepare(4)
    words = np.indices((3,) * 4).reshape(4, -1)
    one = w.pointer(rho, words, (0, 2), -1)[1]
    other = w.pointer(rho, words, (0, 2), 1)[1]
    v = (one - other).reshape(3, 3, 3, 3, 3, 3, 3, 3)
    for site in (0, 2):
        close(np.trace(v, axis1=site, axis2=site + 4), 0)
    # Two disjoint half turns, directly tested using all four bases.
    eye = np.eye(9)
    turn = (eye + 1j * eye[np.arange(9).reshape(3, 3).T.ravel()]) / (1 + 1j)
    circuit = np.kron(turn, turn)
    d = circuit @ (one - other) @ circuit.conj().T
    delta = 0.0
    for b in w.one_visit.bases():
        rotated = np.kron(np.eye(3), np.kron(np.kron(b, b), np.eye(3)))
        x = (rotated.conj().T @ d @ rotated).diagonal().real.reshape(3, 3, 3, 3)
        delta += sum(x[:, j, j, :].sum() for j in range(3)) / 4
    assert -0.006679 < delta < -0.006677
    row = DATA["trials"][w.PAIRS.index((1, 3))]
    close(
        (row["difference"]["matches"][1][2] - row["sum"]["matches"][1][2]) / UNIT,
        delta,
        1e-9,
    )


def test_all_stops():
    assert DATA == w.report()


def test_equal_table_and_entanglement_with_opposite_sign():
    base = w.regions.prepare(3)
    words = np.indices((3,) * 3).reshape(3, -1)
    eye = np.eye(27)
    ids = np.arange(27).reshape(3, 3, 3)
    a, b, c = [
        (eye - eye[ids.swapaxes(i, j).ravel()]) / 2 for i, j in ((0, 1), (1, 2), (0, 2))
    ]
    turn = eye - (1 + 1j) * a
    score = a + 2 * turn.conj().T @ b @ turn
    for phase in (0, 1):
        inputs = []
        for sign in (1, -1):
            hist, _ = w.pointer(base, words, (0, 2), sign)
            total = np.zeros_like(base, dtype=complex)
            for winding in (phase, -phase):
                # Independent pointer superposition. Trace the final pointers.
                state = np.zeros((9, 27), complex)
                for t in range(3):
                    j = 3 * ((t + words[0]) % 3) + (sign * words[2] - t) % 3
                    state[j, np.arange(27)] = np.exp(
                        2j * np.pi * t * winding / 3
                    ) / np.sqrt(3)
                close(np.linalg.norm(state, axis=0), 1)
                prob = abs(state) ** 2 @ np.diag(base)
                close(prob.reshape(3, 3), hist)
                total += base * (state.T @ state.conj()) / 2
            inputs.append(total)
        d = inputs[1] - inputs[0]
        close(d.imag, 0)
        close(np.trace(a @ d), 0)
        close(np.trace(b @ d), 0)
        for observable in (c, score, score - 2 * a):
            close(np.trace(observable @ d), DELTA * (1 if phase == 0 else -0.5))
        close(w.regions.derivative(base, d, 3), 2 * log(2) * np.trace(score @ d) / 3)
