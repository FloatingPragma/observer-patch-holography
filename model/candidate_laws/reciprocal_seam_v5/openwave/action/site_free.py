"""Separate a quadratic interaction from all one-site prices on one held exterior."""

import json
from itertools import combinations, product
from math import asin, hypot, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics as law
from . import cut_modes as line

OUT = Path(__file__).with_suffix(".json")
PARKED = (1, 2, 1, 2)
PAIRS = tuple(combinations(range(4), 2))
SIGNS = tuple(product((-1, 1), repeat=3))


def flux(pair):
    delta = [n - 3 * (i in pair) for i, n in enumerate(PARKED)]
    assert sum(delta) == 0
    return np.cumsum(delta)[:3]


def observe(pair, stop, seats, strict=False, copy=False):
    labels = [5 if i in pair else 4 for i in range(4)]
    if strict:
        assert labels[:2] == [4, 5]
        labels[:2] = [0, 6]
    word = [labels[line.SLOTS.index(i)] for i in range(4)]
    state = law.primary(word, line.EDGES, flux(pair))
    assert len(state) == (4 if strict else 1)
    if copy:
        state = {(w, e, tape + (e[0],)): z for (w, e, tape), z in state.items()}
    records = law.distribution(law.release(state, line.EDGES, stop))
    result = 0.0
    for (labels, fields), p in records.items():
        tags = [i for i, k in enumerate(line.SLOTS) if labels[k] == 5]
        assert len(tags) == 2 and tuple(flux(tags)) == fields
        if set(seats) <= set(tags):
            result += p
    return float(result)


def inputs():
    return {
        "end": [
            [observe((1, y), 1, [0], strict) for strict in (False, True)]
            for y in (2, 3)
        ],
        "centre": [observe((0, 1), 2, [2]), observe((2, 3), 2, [1])],
        "joint": observe((0, 3), 3, [0, 2]),
        "later": observe((0, 1), 9, [3]),
    }


def turn(g, levels):
    """Use the inferred diagonal on all six orders throughout each list."""
    u = np.eye(6)
    for j in range(3):
        where = [j + 1 if i == j else j if i == j + 1 else i for i in range(4)]
        rows = [PAIRS.index(tuple(sorted((where[x], where[y])))) for x, y in PAIRS]
        matrix = np.eye(6) - np.eye(6)[rows] + np.diag(levels)
        u = expm(-1j * g * matrix) @ u
    return u


def probability(u, start, seat, lists, strict=False):
    v = np.eye(6)[:, PAIRS.index(start)]
    if strict:
        assert start[0] == 1
        v = (v - np.eye(6)[:, PAIRS.index((0, start[1]))]) / sqrt(2)
    w = np.linalg.matrix_power(u, lists) @ v
    return float(sum(abs(w[j]) ** 2 for j, pair in enumerate(PAIRS) if seat in pair))


def decode(data):
    p2, p3 = data["end"]
    u, v = ((a - 0.5) / p for p, a in (p2, p3))
    scale = hypot(1, u)
    g = asin(scale * sqrt(p2[0])) / scale
    magnitudes = [
        line.magnitude(p, g) for p in (*data["centre"], data["joint"] / (1 - p3[0]))
    ]
    prices, candidates = [], []
    for s in SIGNS:
        a, b, c = np.multiply(s, magnitudes)
        diag = np.array([2 * a, 0, 2 * c, -2 * u, 2 * (c - v), 2 * (c - v + b)])
        prices.append(diag)
        candidates.append(probability(turn(g, diag), (0, 1), 3, 3))
    [i] = [i for i, p in enumerate(candidates) if abs(p - data["later"]) < 0.01]
    return g, prices[i], candidates


def interaction(levels):
    a, b, c, d, e, f = levels
    return np.array([b - c - d + e, a - b - e + f]) / 18


def report():
    reg = line.registration()
    assert all(n <= len(branch) for n, branch in zip(PARKED, line.ARMS, strict=True))
    data = inputs()
    g, levels, select = decode(data)
    pred = probability(turn(g, levels), (1, 3), 2, 4, strict=True)
    return {
        **reg,
        "parked": PARKED,
        "inputs": data,
        "sign_check": select,
        "g": g,
        "levels": levels.tolist(),
        "invariants": interaction(levels).tolist(),
        "held": {
            "forecast": pred,
            "direct": observe((1, 3), 12, [2], True),
            "copy": observe((1, 3), 12, [2], True, True),
        },
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
