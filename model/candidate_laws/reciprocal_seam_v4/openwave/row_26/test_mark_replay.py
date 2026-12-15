"""Direct two-path release and sign readout without using return lags in the replay.

Rows and columns index blank or the location of one colour 2 on each path.
An X projection at site j merges entry j into the blank with the chosen sign.
Marks elsewhere leave distinguishable records. Thus summing squared amplitudes
after the two merges gives a raw joint probability. Independent tap choices on
fresh copies multiply the *averaged* probabilities, conditional on the common
launch sign. Only the blank and a mark on both chosen taps can interfere.
"""

from itertools import product
from math import pi, sqrt

import numpy as np

from ...dynamics import Sector
from . import signed_marks as marks


def sweep(n):
    edges = [(i, i + 1) for parity in (0, 1) for i in range(parity, n - 1, 2)]
    empty = dict.fromkeys(range(n), 1)
    zeros = [0] * (n - 1)
    vacuum = Sector(edges, empty, zeros)
    path = Sector(edges, empty | {0: 2}, zeros)
    assert vacuum.exterior == path.exterior
    slots = np.argsort([w.index(2) for w in path.words])
    u = np.zeros((n + 1, n + 1), complex)
    u[0, 0] = vacuum.evolve(2)[0]
    for j, col in enumerate(slots, 1):
        u[1:, j] = path.evolve(2, np.eye(n)[col])[slots]
    return u


def taps(state, first):
    # For each setting sum all four physical ± outcomes into the two reply bins.
    result = np.zeros((8, 2))
    for k, (i, j) in enumerate(product(range(2), range(4))):
        for a, b in product((-1, 1), repeat=2):
            x = state.copy()
            x[0, :] += a * x[first + i, :]
            x[first + i, :] = 0
            x[:, 0] += b * x[:, first + j]
            x[:, first + j] = 0
            answer = a * b * (1 if j < 2 else -1)
            result[k, (1 + answer) // 2] += np.vdot(x, x).real / 4
    np.testing.assert_allclose(result.sum(axis=1), 1, atol=2e-13, rtol=0)
    return result


def replay(u, first, indices, g, stops):
    # J_k Ω = (F† ⊗ F†)^k (E ⊗ D), since F leaves the blank fixed.
    launch = np.zeros_like(u)
    launch[first : first + 2, first : first + 4] = np.array([1, 1, -1, -1]) / sqrt(8)
    packet = np.zeros_like(u, dtype=complex)
    for k, z in zip(indices, g, strict=True):
        back = np.linalg.matrix_power(u.conj().T, k)
        packet += sqrt(pi) * z * (back @ launch @ back.T)
    hist = []
    for sign in (1, -1):
        state = -1j * sign * packet
        state[0, 0] = 1
        state /= np.linalg.norm(state)
        empty = abs(state[0, 0]) ** 2
        rows = []
        for _ in stops:
            rows.append(taps(state, first))
            state = u @ state @ u.T
        hist.append(rows)
    return empty, np.array(hist)


def test_forward_signed_marks():
    end = 5
    n = 4 * end + 8
    u = sweep(n)
    idx = np.array([1, 2, 3])
    stops = np.arange(end + 1)
    real = np.array([marks.p.jet(t / 160, 1 / 80)[0] for t in (-1, 0, 1)])
    cases = (real, 1j * real, real * np.array([1 + 1j, 1, 1 - 2j]))
    controls = []
    for g in cases:
        for rate in (marks.guide.RATE, 0):
            # The detector forecast alone has access to the calibrated lag tape.
            tape = marks.guide.ordered(marks.guide.tapes(end, rate))
            predicted, mean = marks.launch(idx, g, stops, tape)
            rates = marks.probabilities(predicted, mean)
            blank, hist = replay(
                u if rate else np.eye(n + 1), 2 * end + 3, idx, g, stops
            )
            assert abs(rates["blank_chance"] - blank) < 2e-13
            replies = hist.mean(axis=2)
            np.testing.assert_allclose(
                replies[:, :, 1], (1 + np.stack([mean, -mean])) / 2, rtol=0, atol=2e-13
            )
            agree = (replies**2).sum(axis=-1).mean(axis=0)
            np.testing.assert_allclose(agree, rates["agree"], atol=2e-13, rtol=0)
            independent = (replies.mean(axis=0) ** 2).sum(axis=-1)
            np.testing.assert_allclose(independent, 0.5, atol=2e-13, rtol=0)
            repeat_taps = (hist**2).sum(axis=-1).mean(axis=(0, 2))
            controls.append((agree, repeat_taps))
    real_live, real_frozen, rotated_live = (
        controls[0][0],
        controls[1][0],
        controls[2][0],
    )
    assert np.max(real_live - real_frozen) > 0.001
    assert np.max(abs(rotated_live - real_live)) > 0.001
    assert max(np.max(shared - ordinary) for ordinary, shared in controls) > 0.001
