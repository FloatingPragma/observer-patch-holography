"""Check the positive witness from the actual routes and a time-domain recurrence."""

import json
import unittest
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from ...support import partitions
from ..pairs import Calendar
from ..routes import Meter, adjacency, sharp_words, source
from .calc import conflict


class Common(unittest.TestCase):
    def test_positive(self):
        d, g = source()
        m = Meter(g)
        c = Calendar(g, m)
        r = d["positive"]
        raw = json.loads((Path(__file__).parent / "receipt.json").read_bytes())[
            "positive"
        ]
        n = raw["wait"]
        order = list(partitions(tuple(range(9))))[raw["partition"]]
        # Iterate the impulse recurrence on unit columns. Split base 10^7
        # to keep every integer product below 2^63.
        H = csr_matrix(c.H.astype(np.int64))
        scale = 10**14

        def mul(x, k):
            self.assertLess(abs(x).max(), 2 * scale)
            base = 10**7
            a = H @ (x // base)
            b = H @ (x % base)
            den = k * c.factor
            return (a // den) * base + ((a % den) * base + b) // den

        sites = sorted(
            {
                c.edges.index((a, b))
                for _, _, first, _ in raw["assignments"]
                for a, b in first
            }
        )
        u = np.eye(len(c.edges), dtype=np.int64)[:, sites] * scale
        v = u - mul(u, 18)
        for _ in range(1, n):
            u, v = v, 2 * v - u - mul(v, 9)
        # Chebyshev forcing of norm ≤ sqrt(105) per step.
        err = 11 * n * (n + 1) // 2
        words = list(sharp_words(1))
        graph = adjacency(words)
        support = []
        for result, launch, first, last in raw["assignments"]:
            support.append(result)
            start = dict(zip(r["sites"], words[launch]))
            positions = dict(start)
            pots = [sum(m.exact[a, i] * x for a, x in start.items()) for i in g]
            prior = F()
            pulse = {}
            for moves in (first, last):
                self.assertEqual(2 * len(moves), len(set(sum(moves, []))))
                for a, b in moves:
                    i = c.edges.index((a, b))
                    x = positions.pop(a, None)
                    y = positions.pop(b, None)
                    if x is not None:
                        positions[b] = x
                    if y is not None:
                        positions[a] = y
                    diff = (y or 0) - (x or 0)
                    grad = F(pots[a] - pots[b], m.den)
                    prior += (
                        diff**2
                        + 2 * diff * grad
                        + 2 * abs(diff) * F(r["residual_radius"])
                    ) / 18
                    if moves is first:
                        pulse[sites.index(i)] = diff
                    else:
                        for j, q in pulse.items():
                            prior += F(
                                diff * q * int(v[i, j]) + abs(diff * q) * err, 9 * scale
                            )
                self.assertLessEqual(prior, F(1, 10**6))
            target = raw["placement"]
            self.assertEqual(set(positions), set(target))
            self.assertEqual(
                tuple(positions[target[t]] for t in order) + (positions[target[-1]],),
                words[result],
            )
        self.assertEqual(len(set(support)), 63)
        A = np.zeros((81, 81))
        for j, row in enumerate(graph):
            A[j, list(row)] = 1
        self.assertGreater(np.linalg.eigvalsh(A[np.ix_(support, support)])[-1], 7.01159)

    def test_pair(self):
        # cos(theta) ≤ −1/2 on the first route, ≥1/2 on the second.
        self.assertTrue(conflict([(1, 2)], [(1, -2)]))
        self.assertFalse(conflict([(1, 2)], [(1, -2), (-1, 0)]))
