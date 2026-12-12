"""Direct checks without the modular and coverage shortcuts."""

from itertools import combinations
import json
import unittest

import networkx as nx
from . import check, search


class TestThreshold(unittest.TestCase):
    def test_hash_collisions(self):
        p = search.PRIME
        f = [0, 1, 1, 1, 2, 2, p - 1, p - 1, p - 4, 1 << 23, p - (1 << 23)]
        targets = [0, 1, 2, p - 1, p - 2, 1 << 23]
        expected = set()
        for z in combinations(range(len(f)), 6):
            for lower in combinations(range(len(f)), 2):
                if not set(z).isdisjoint(lower):
                    continue
                tag = (sum(f[j] for j in z) - 3 * sum(f[j] for j in lower)) % p
                if tag in targets:
                    expected.add((targets.index(tag), (z, lower)))
        self.assertCountEqual(list(search.scan(f, targets)), expected)

    def test_coverage(self):
        g = nx.path_graph(11)
        patterns = {
            (z, q)
            for z in combinations(g, 6)
            for q in combinations(g, 2)
            if set(z).isdisjoint(q) and (sum(z) + 2 * sum(q)) % 13 == 0
        }
        for positive, pool in [(0, False), (1, False), (1, True)]:
            actual = check.classify(g, patterns, positive, pool)
            expected = []
            for sites in combinations(g, 9):
                u = set(sites)
                for j in set(g) - u if positive and not pool else {-1}:
                    zs = [
                        set(z)
                        for z, q in patterns
                        if set(z) <= u
                        and len(set(q) - u) == positive
                        and (j == -1 or j in q)
                    ]
                    if all(
                        any(x in z for z in zs) and any(x not in z for z in zs)
                        for x in u
                    ):
                        expected.append((j, sites, len(zs)))
            self.assertTrue(expected)
            self.assertCountEqual(
                [(r["probe"], tuple(r["sites"]), r["terms"]) for r in actual], expected
            )

    def test_three_pieces(self):
        d, g = search.work.source()
        m = search.work.Meter(g)
        receipt = json.loads((search.HERE / "receipt.json").read_text())
        for key in ("neutral", "positive"):
            example = receipt[key]["sharp"]["example"]
            row = d[key]["rows"][example["input_index"]]
            z, lower = example["charges"]
            price = m.certificate((z, lower))["work"]
            self.assertEqual(price, row["gradient"])
            groups = example["groups"]
            u = set(sum(groups, []))
            self.assertNotIn(example["probe"], u)
            self.assertEqual(example["probe"] in lower, key == "positive")
            self.assertEqual(len(u), 9)
            self.assertEqual(nx.number_connected_components(g.subgraph(u)), 3)
            for part in groups:
                self.assertTrue(nx.is_connected(g.subgraph(part)))
                self.assertEqual(len(set(z).intersection(part)), 2)
