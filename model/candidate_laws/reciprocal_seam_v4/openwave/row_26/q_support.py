"""Six-word robustness of a two-pair coherence check using Q alone."""

import json
from fractions import Fraction as F
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import q_release as q

OUT = Path(__file__).with_suffix(".json")
BINS = (0, 2, -2, 4, -4)


def setup():
    p, h, s, ids = q.apparatus()
    # AD AC BD BC AB CD. Check all six electric answers independently.
    order = ids + [s.swaps[0, i] for i in ids[1:3]]
    tap = tuple(p.reg["panels"]["Q"]["tap"])
    for i, value in zip(order, (0, 2, -2, 0, 4, -4), strict=True):
        start = q.sharp(h, s, i, False)
        e, _ = q.fb.step(p.chart, (start, [F()] * len(p.chart.area)))
        assert 9 * e[tap] == value
    eye = np.eye(6)
    turns = [
        np.column_stack([s.evolve(n, eye[j])[order] for j in order]) for n in (1, 2)
    ]
    first = turns[0] / turns[0][0, 0]
    assert abs(first[3, 3] - 1) < 1e-13
    return p.faces["runs"]["level202-r3000"], np.array(s.fluxes)[order], first, turns[1]


def read(x):
    y = abs(x) ** 2
    return np.array([y[0] + y[3], y[1], y[2], y[4], y[5]])


def examples(first):
    plus = np.array([0, 1, 1, 0, 0, 0], complex) / sqrt(2)
    flip = first @ plus
    flip[4:] *= -1

    def phase_pair(sign):
        y = plus / sqrt(2)
        for j, t in ((1, 1), (2, sign)):
            z = first[j, j].conjugate() * first[j + 3, j]
            y[j + 3] = 0.5j * t * z / abs(z)
        return first.conj().T @ y

    return {
        "plus": plus,
        "reversed": first.conj().T @ flip,
        "parallel": phase_pair(1),
        "crossed": phase_pair(-1),
    }


def ordinary(leak, p, active, u, v):
    r, d = abs(u + v) / 2, abs(u - v) / 2
    z = sqrt(1 - (abs(u) ** 2 + abs(v) ** 2) / 2)
    return min(1.0, leak + ((sqrt(active) + d * sqrt(p) + z * sqrt(leak)) / r) ** 2)


def recover(early, pair, weight):
    p = sum(early[1:3])
    leak = sum(early[3:])
    a, b = [(1 - r[0] + sum(r[1:3]) - (1 - weight) * p - leak) / 2 for r in pair]
    return np.array([(a + b - weight * p) / 2, (a - b + weight * p) / (2 * weight)])


def study(x, flux, first, both):
    u, v = first[1, 1], first[2, 2]
    theta = np.angle(u * v.conjugate())
    gamma = abs(u * v)
    early, middle, last = map(read, [x, first @ x, both @ x])
    p = sum(early[1:3])
    leak = sum(early[3:])
    pair = []
    for angle in (-theta / 8, (pi - theta) / 8):
        y = x * np.exp(-1j * angle * flux[:, 1:].sum(axis=1))
        pair.append(
            sum(
                read(both @ (y * np.exp(-1j * j * pi * flux[:, 0] / 6)))
                for j in range(3)
            )
            / 3
        )
    bad = recover(early, pair, gamma)
    active = sum(last[1:3])
    eps = 0.001
    return {
        "Q": np.array([early, middle, last]).tolist(),
        "phased": np.array(pair).tolist(),
        "leakage": float(leak),
        "recovered": bad.tolist(),
        "outside": float(leak + sum(bad)),
        "upper": ordinary(leak, p, active, u, v),
        "upper_at_001": ordinary(leak + eps, min(1.0, p + eps), active + eps, u, v),
    }


def report():
    manifest, flux, first, both = setup()
    return {
        "manifest": manifest,
        "ninths": BINS,
        "words": (*q.NAMES, "AB", "CD"),
        "cases": {
            name: study(x, flux, first, both) for name, x in examples(first).items()
        },
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
