"""Check the census by a different ground, exhaustive cuts and charges."""

import json
import unittest
from fractions import Fraction as F
from itertools import combinations, permutations, product

import networkx as nx
import numpy as np
from sympy.polys.matrices import DomainMatrix

from ....electric import swap_term
from .study import HERE, RAW


class Local(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(RAW.read_bytes())
        basis = json.loads(
            (HERE.parent / "unconditional_breakup/receipt.json").read_bytes()
        )
        cls.g = nx.Graph(basis["edges"])
        cls.triples = [
            t
            for t in combinations(range(80), 3)
            if sum(cls.g.has_edge(a, b) for a, b in combinations(t, 2)) >= 2
        ]
        # Solve with owner 79 as independent ground. Build the graph
        # Laplacian one edge at a time from the saved enrolments.
        lap = [[0] * 79 for i in range(79)]
        for x, y in cls.g.edges:
            for u, v in ((x, y), (y, x)):
                if u < 79:
                    lap[u][u] += 1
                    if v < 79:
                        lap[u][v] -= 1
        numerator, den = DomainMatrix.from_list_sympy(79, 79, lap).inv_den()
        cls.den = int(den)
        cls.G = np.zeros((80, 80), dtype=object)
        cls.G[:79, :79] = np.array(
            [[int(v) for v in row] for row in numerator.to_Matrix().tolist()],
            dtype=object,
        )
        d = cls.G.diagonal()
        cls.R = d[:, None] + d[None, :] - 2 * cls.G

    def test_all_cuts(self):
        # Include each undirected listening option once. Compare transfer
        # coefficients via the four-resistance identity in both directions.
        G, R, den = self.G, self.R, self.den
        triples = self.triples
        self.assertEqual(len(triples), self.data["apertures"])
        choices = [list(combinations(t, 2)) for t in triples]
        listen = [
            [(x, y) for x in t for y in self.g[x]] + u
            for t, u in zip(triples, choices, strict=True)
        ]
        signal = {}
        for i, t in enumerate(triples):
            for j in range(i):
                if set(t).intersection(triples[j]):
                    continue
                rows = []
                for a, b in ((i, j), (j, i)):
                    # Potential per receiver for every sending dipole.
                    for x, y in choices[a]:
                        v = R[x] - R[y]
                        rows.append(max(abs(v[w] - v[z]) for w, z in listen[b]))
                signal[i, j] = F(max(rows), 2 * den)
        self.assertEqual(G[79, 79], 0)
        hits = {}
        counted = 0
        threshold = F(self.data["checked_through"])
        for a, b, c in combinations(range(len(triples)), 3):
            if (b, a) in signal and (c, a) in signal and (c, b) in signal:
                counted += 1
                x, y, z = signal[b, a], signal[c, a], signal[c, b]
                cheapest = min(max(x, y), max(x, z), max(y, z))
                if cheapest <= threshold:
                    hits[triples[a], triples[b], triples[c]] = cheapest
        self.assertEqual(counted, self.data["placements"])
        saved = {
            tuple(map(tuple, r["groups"])): F(r["strength"])
            for r in self.data["frontier"]
        }
        self.assertEqual(hits, saved)

    def test_all_prices(self):
        # Independent minimization with the resistance formula and explicit
        # positive and negative stocks, omitting neutral loads from the sums.
        R = self.R
        for row in self.data["frontier"]:
            occupied = sum(row["groups"], [])
            probe = sorted(set(range(80)) - set(occupied))
            for key, minor in [("neutral", False), ("positive", True)]:
                best = None
                for weak in product(*row["groups"]):
                    tips = sorted(set(occupied) - set(weak))
                    for j in range(3):
                        lows = [x for i, x in enumerate(weak) if (i == j) == minor]
                        core = -sum(R[a, b] for a, b in combinations(tips, 2))
                        core += 3 * sum(R[a, b] for a, b in product(tips, lows))
                        if minor:
                            core += min(
                                3 * R[np.ix_(tips, probe)].sum(axis=0)
                                - 9 * R[lows[0], probe]
                            )
                        else:
                            core -= 9 * R[lows[0], lows[1]]
                        if best is None or core < best:
                            best = core
                self.assertEqual(F(best, 18 * self.den), F(row[key]["work"]))

    def test_late_choice(self):
        # Weak final destination y rather than x, regardless of where it
        # started. Work entirely within a three-holder path.
        for weak, delta in ((4, 1), (5, 4)):
            for opening in set(permutations((weak, 1, 2))):
                start = opening.index(weak)
                records = []
                for target in range(3):
                    row = list(opening)
                    pulse = [0, 0]
                    while row.index(weak) != target:
                        u = row.index(weak)
                        p = u if u < target else u - 1
                        v = swap_term(row[p], row[p + 1])
                        row[p], row[p + 1] = v.left, v.right
                        pulse[p] += v.flux
                    records.append(pulse)
                for x, y in combinations(range(3), 2):
                    self.assertEqual(
                        [b - a for a, b in zip(records[x], records[y], strict=True)],
                        [delta * int(x <= e < y) for e in range(2)],
                    )
                self.assertEqual(records[start], [0, 0])

    def test_lost_aperture(self):
        # Price a screened two-star breakup and check that it really fails
        # the three connected apertures, even after all possible regroupings.
        tips = [3, 4, 6, 11, 16, 37]
        negatives = [0, 9]
        q = np.zeros(80, dtype=object)
        q[tips] = 1
        q[negatives] = -3
        self.assertEqual(F(q @ self.G @ q, 18 * self.den), F(1, 3))
        for probe in [7, 9]:
            core = set(tips + negatives + [1, 7 if probe == 7 else 2]) - {probe}
            self.assertEqual(len(core), 9)
            options = [
                set(t)
                for t in self.triples
                if set(t) <= core and len(set(t) & set(tips)) == 2
            ]
            self.assertFalse(
                any(len(a | b | c) == 9 for a, b, c in combinations(options, 3))
            )


if __name__ == "__main__":
    unittest.main()
