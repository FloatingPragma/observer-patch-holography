"""Independent controls for the receipt and the two-level construction."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations
import json
from math import sqrt
import unittest

import networkx as nx
import numpy as np

from ..coherent_exit.overlap.common.attainable import crosscheck
from . import check as work


class WorkTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data, cls.g = work.source()
        cls.report = json.loads(work.RAW.read_bytes())
        cls.p = cls.report["modulus"]
        cls.f = cls.report["potential_modulus"]

    def test_work_arithmetic(self):
        """Change the receipts after waits and turnovers, without pricing a gradient reset."""
        C, k = work.chart(self.g)
        edges = sorted(self.g.edges)
        meter = work.Meter(self.g)
        den = meter.den
        q = dict.fromkeys(self.g, 0)
        q.update({x: 1 for x in (3, 16, 7, 8, 6, 11)})
        q.update({0: -3, 9: -3})
        v = meter.exact @ np.array(list(q.values()), dtype=object)
        E = np.array([F(v[a] - v[b], den) for a, b in edges], dtype=object)
        B = np.array([F(0) for _ in k], dtype=object)

        def energy():
            return (E @ E + ((B * np.array(k)) @ B - 2 * (E @ C) @ B) / 6) / 18

        def residue(value):
            return value.numerator * pow(value.denominator, -1, self.p) % self.p

        base = energy()
        receipt = 0
        for t, (a, b) in enumerate(
            [(0, 3), (3, 1), (1, 18), (4, 8), (0, 16), (7, 6), (9, 37)]
        ):
            for _ in range(t):
                B -= 2 * (E @ C) / np.array(k)
                E += (B @ C.T) / 3
            E[edges.index(tuple(sorted((a, b))))] += (1 if a < b else -1) * (
                q[b] - q[a]
            )
            receipt += (self.f[a] - self.f[b]) * (q[b] - q[a])
            q[a], q[b] = q[b], q[a]
            self.assertEqual(residue(9 * den * (energy() - base)), receipt % self.p)
        self.assertNotEqual(receipt % self.p, 0)
        self.assertNotEqual(receipt % self.p, -receipt % self.p)

    def test_triples_and_support(self):
        """Generate triples from length-two walks, then check each large block spectrally."""
        for sector, key in enumerate(("neutral", "positive")):
            words = list(work.sharp_words(sector))

            def index(sites, word):
                return sum(self.f[a] * x for a, x in zip(sites, word)) % self.p

            opens = [index(self.data[key]["sites"], w) for w in words]
            gaps = {(x - y) % self.p for x, y in permutations(opens, 2)} | {0}
            possible = nx.Graph()
            for a, b in combinations(self.g, 2):
                if any((self.f[a] - self.f[b]) * d % self.p in gaps for d in (1, 4)):
                    possible.add_edge(a, b)
            triples = {
                tuple(sorted((a, b, c)))
                for a in possible
                for b, c in combinations(possible[a], 2)
            }
            self.assertEqual(
                sorted(triples), list(map(tuple, self.report[key]["triples"]))
            )
            q = np.array(words)
            graph = ((q[:, None, :] != q[None, :, :]).sum(2) == 2).astype(int)
            self.assertEqual(np.linalg.eigvalsh(graph).round(5)[-1], 8)
            histogram = Counter()
            for a, b, c in combinations(triples, 3):
                owners = a + b + c
                if len(set(owners)) < 9 or nx.is_connected(self.g.subgraph(owners)):
                    continue
                buckets = defaultdict(list)
                for j, w in enumerate(words):
                    out = index(owners, w)
                    for x in opens:
                        buckets[(out - x) % self.p].append(j)
                histogram[max(map(len, buckets.values()))] += 1
                for ids in buckets.values():
                    if len(ids) > 7:
                        A = graph[np.ix_(ids, ids)]
                        self.assertLessEqual(np.linalg.eigvalsh(A)[-1], 7 + 1e-10)
            self.assertEqual(
                sorted(histogram.items()),
                list(map(tuple, self.report[key]["maximum_support_histogram"])),
            )

    def test_native_signal(self):
        """Numerically trace the actual signed 48-colour amplitudes in each register level."""
        raw = json.loads(work.DETECTOR.read_bytes())
        routes = json.loads(work.arms.SRC.read_bytes())["positive"]["assignments"]
        prices = dict(
            self.report["selected_positive"]["gain_after_first_and_second_by_output"]
        )
        words = list(work.sharp_words(1))
        C, k = work.chart(self.g)
        C, area = C.astype(float), np.array(k) / 6
        signed, E0, B0 = crosscheck.launch(self.g, words, C, area)
        out, E, B = crosscheck.movement(
            self.g, words, routes, raw["occupied"], signed, E0, B0, C, area
        )
        start = crosscheck.work(E0, B0, C, area)
        end = crosscheck.work(E, B, C, area)
        levels = {}
        for (i, j, *_), w in zip(routes, end, strict=True):
            delta = start[j] - w
            lo, hi = prices[i][-1]
            self.assertTrue(lo / work.S <= delta <= hi / work.S)
            levels[i] = (0.183 + delta) / 0.436
        loops = np.array(json.loads((work.arms.HERE / "loops.json").read_bytes()))
        result = 0
        for component in (lambda x: x, lambda x: 1 - x):
            sub = {i: v * sqrt(component(levels[i])) for i, v in raw["weights"]}
            signal, *_ = crosscheck.detector(
                self.g, words, routes, raw["occupied"], out, E, B, C, area, loops, sub
            )
            result += (
                signal
                * sum(a * a for a in sub.values())
                / sum(v * v for i, v in raw["weights"])
            )
        print("Two-level numerical comparison", result)
        self.assertGreater(result, 7.000006150)
        self.assertLess(result, 7.011592471)

    def test_sigma_and_sign(self):
        """Verify the variance inequality with phases and its saturating example."""
        for angle in (0, 0.1, 1, 2):
            a, b = np.sqrt([0.7, 0.3])
            u, v = np.array([a, b]), np.array([b, a * np.exp(1j * angle)])
            H = np.diag([0, 0.436])

            def stats(x):
                y = H @ x
                mean = (x.conj() @ y).real
                return mean, np.linalg.norm(y - mean * x)

            x, sigma = stats(u)
            y, tau = stats(v)
            limit = (sigma + tau) / np.hypot(sigma + tau, x - y)
            self.assertLessEqual(abs(u @ v), limit + 1e-14)
            if angle == 0:
                self.assertAlmostEqual(abs(u @ v), limit)
                self.assertGreater(abs(u @ v), sigma / np.hypot(sigma, x - y))


if __name__ == "__main__":
    unittest.main()
