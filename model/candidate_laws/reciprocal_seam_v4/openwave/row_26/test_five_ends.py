"""All-column end measurements on the five-holder 12,01,34,23 release."""

from itertools import product
from math import log

import numpy as np


def swap(i, j):
    labels = np.arange(27).reshape(3, 3, 3)
    return np.eye(27)[labels.swapaxes(i, j).ravel()]


EYE = np.eye(27)
L, R, CROSS = [(EYE - swap(i, j)) / 2 for i, j in [(0, 1), (1, 2), (0, 2)]]
T12 = EYE - (1 + 1j) * L
T23 = EYE - (1 + 1j) * R
Q = L + 2 * T12.conj().T @ R @ T12


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=3e-13)


def bases():
    yield np.eye(3)
    j = np.arange(3)
    for a in range(3):
        yield np.exp(2j * np.pi * (a * j[:, None] ** 2 + np.outer(j, j)) / 3) / np.sqrt(
            3
        )


def end_maps(f):
    # K[x,y] contracts just the end of the contact, initial x and final y.
    swap_end = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
    turn = (np.eye(9) + 1j * swap_end) / (1 + 1j)
    put = np.array([np.kron(v[:, None], np.eye(3)) for v in f.T])
    k = np.array([[u.conj().T @ turn @ v for u in put] for v in put])
    second = k.conj().swapaxes(-2, -1) @ k
    return k, (second.sum(axis=0) - second) / 2


def effects():
    # Sum actual branches, including the two initial 1/3 tag probabilities.
    # A discarded contact on an unobserved disjoint pair is trace preserving.
    count = np.zeros((6, 27, 27), complex)
    for f in bases():
        k, blank = end_maps(f)
        for x, y, t, z in product(range(3), repeat=4):
            if x == y or t == z:
                continue
            first = np.kron(k[x, y], np.kron(np.eye(3), k[t, z]))
            w = T12 @ T23 @ first @ T12
            wd = w.conj().T / 36  # four bases, nine pairs of tags
            count[0] += wd @ w
            if y == z:
                count[1] += wd @ w
            for i, reply in enumerate((y, z)):
                count[2 + i] += wd @ np.kron(blank[x, reply], np.eye(9)) @ w
                count[4 + i] += wd @ np.kron(np.eye(9), blank[t, reply]) @ w
    return count


def test_both_stops_all_columns_and_three_flags():
    success, match, v6, u6, v7, u7 = effects()
    close(success, EYE / 9)
    p23 = T12.conj().T @ R @ T12
    close(9 * match, T12.conj().T @ (EYE - CROSS) @ T12 / 2)
    close(9 * v7, (3 * EYE - L) / 8)
    close(9 * u7, (3 * EYE - p23) / 8)
    close(9 * v6, (6 * EYE - L - 9 * match) / 16)
    close(9 * u6, (5 * EYE - p23) / 16)
    before = np.linalg.eigvalsh(Q)
    beta = 2 * log(2) / 3
    weights = np.exp(-beta * before)
    mean = weights @ before / weights.sum()
    assert abs(mean - 0.57550638267) < 1e-11
    for hit, a, b, gain in (
        ((16 * v6 + 32 * u6 + match) / 49, 16, 49, 261.98864691),
        ((v7 + 2 * u7) / 3, 9, 24, 162.41507752),
    ):
        close(a * EYE - 9 * b * hit, Q)
        for flag in [EYE - success, hit, success - hit]:
            assert np.linalg.eigvalsh(flag).min() > 0
        r = (a - mean) / b
        assert abs(9 * b * beta / log((1 - r) / r) - gain) < 1e-8


def test_five_visit_blind_pair():
    # Just after visit one, the two outside interior colours agree.
    # Site 2 is invisible at the ends until the visit after the next 12.
    after = EYE[:, [0, 3]]  # 000 and 010
    columns = T12.conj().T @ after
    close(columns.conj().T @ Q @ columns, np.diag([0, 1.5]))
    for v in after.T:
        outer = v.reshape(3, 3, 3).transpose(0, 2, 1).reshape(9, 3)
        close(outer @ outer.conj().T, np.diag([1] + [0] * 8))
