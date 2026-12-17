"""Alternate reconstruction by finite excursions and direct source-return paths."""

import json
from fractions import Fraction as F
from itertools import product

import numpy as np

from . import survey as w


def test_receipt():
    data = w.survey()
    assert json.loads((w.HERE / "readings.json").read_text()) == data
    for label, n in (("guide", 84), ("fork", 35)):
        case = data[label]
        assert len(case["trials"]) == n
        for a, x, b, T, r, s, q in case["trials"]:
            # Invert from source departures and the side of the absorbing mark.
            R, S, Q = map(F, (r, s, q))
            assert S / R == b - x and S / (1 - R) == x - a
            assert 2 * (Q - S) == T
            assert S == (F(b - a, 2) ** 2 - (x - F(a + b, 2)) ** 2) / (b - a)
        assert set(case["launch_success"].values()) <= {"1", "1/2"}


def test_clock_trace():
    # Actual phase of each active edge, including turns between layers.
    for names, ranks in w.sources().values():
        layers = w.register(names, ranks)
        P = len(layers)
        for x in range(1, len(ranks) - 1):
            for bits in product((0, 1), repeat=7):
                i = x
                elapsed = 0
                for n, b in enumerate(bits, 1):
                    j, d = w.next_at(layers, i, b)
                    assert j == i + 2 * b - 1
                    elapsed += d
                    i = j
                    if j in (0, len(ranks) - 1):
                        break
                dist = abs(i - x)
                while i != x:
                    i, d = w.next_at(layers, i, int(i < x))
                    elapsed += d
                assert 2 * elapsed == P * (n + dist)


def test_partial_monitoring():
    # Centre of an arm of length four. Sum one full phase cycle exactly.
    probs = [F(1, 2), F(1), F(1, 2), F(0)]
    exit4 = sum(prob / F(4 * 2**m) for m, prob in enumerate(probs)) / (1 - F(1, 16))
    assert exit4 == F(3, 10)
    for names, ranks in w.sources().values():
        layers = w.register(names, ranks)
        for i in range(1, len(ranks) - 1):
            for j in range(len(ranks)):
                d = abs(i - j)
                if not 1 <= d <= 4:
                    continue
                p, q, _ = w.excursion(layers, i, j, False)
                assert p <= (exit4 if d == 4 else F(1, d)) <= q


def test_guide_first_launch():
    names, ranks = w.sources()["guide"]
    layers = w.register(names, ranks)
    edges = sorted(zip(range(9), range(1, 10), strict=True), key=lambda e: ranks[e[0]])
    for x in range(1, 8):
        s = w.dynamics.Sector(edges, {i: 4 * int(i == x) for i in range(10)}, [0] * 9)
        z = s.evolve(w.phase(layers, x))
        assert np.isclose(
            abs(z[0]) ** 2, float(w.launch(layers, x)), atol=1e-13, rtol=0
        )
    assert w.clock(layers, 0, 4, 8) == [0, 4, 8, 16, "1/2", "2", "10"]
    assert w.clock(layers, 0, 4, 6) == [0, 4, 6, 8, "2/3", "4/3", "16/3"]
    assert w.clock(layers, 2, 4, 8) == [2, 4, 8, 8, "1/3", "4/3", "16/3"]
