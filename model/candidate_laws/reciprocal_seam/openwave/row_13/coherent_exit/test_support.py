"""Controls for the split, work limit, sector decoder and path erasure."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import json
import unittest

import networkx as nx
import numpy as np

from .support import (
    HERE,
    adjacency,
    certificate,
    group,
    partitions,
    sharp_words,
    source,
)


class Coherent(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data, cls.g = source()
        cls.saved = json.loads((HERE / "receipt.json").read_bytes())

    def test_witness_and_regrouping(self):
        # Full support attains eight on the uniform vector. A fixed
        # minority position deletes precisely two exchanges on each word.
        self.assertEqual(len(set(partitions(tuple(range(9))))), 280)
        for i in (0, 1):
            words = list(sharp_words(i))
            A = adjacency(words)
            self.assertEqual(certificate(range(81), A, F(8)), 0)
            with self.assertRaises(ValueError):
                certificate(range(81), A, F(7))
            self.assertEqual(certificate(range(0, 81, 3), A, F(6)), 0)
            for j, q in enumerate(words):
                links = set()
                for a, b in combinations(range(9), 2):
                    r = list(q)
                    r[a], r[b] = r[b], r[a]
                    if q != tuple(r) and tuple(r) in words:
                        links.add(words.index(tuple(r)))
                self.assertEqual(links, set(A[j]))

    def test_all_disconnected_bookings(self):
        # Recurse on the first available station instead of the first edge.
        for name in ("neutral", "positive"):
            sites = self.data[name]["sites"]

            def count(todo, layout):
                if not todo:
                    return int(not nx.is_connected(self.g.subgraph(layout[:9])))
                a, *tail = todo
                found = count(tail, layout)
                for b in self.g[a]:
                    if b in layout and b not in tail:
                        continue
                    if b in sites and b not in tail:
                        continue
                    nxt = [b if i == a else a if i == b else i for i in layout]
                    found += count([x for x in tail if x != b], nxt)
                return found

            for mode, n in (("pinned", 9), ("mobile", 10)):
                self.assertEqual(
                    count(sites[:n], sites), self.saved[name][mode]["split_matchings"]
                )

    def test_reversible_controller(self):
        for name in ("neutral", "positive"):
            rows = self.data[name]["rows"]
            for mode in ("pinned", "mobile"):
                terminal = []
                for row in rows:
                    arm = row[mode]
                    if "steps" not in arm:
                        continue
                    positions = self.data[name]["sites"].copy()
                    for a, b in arm["steps"]:
                        positions = [
                            b if x == a else a if x == b else x for x in positions
                        ]
                    block, p = group(tuple(positions))
                    terminal.append((block, tuple(row["q"][i] for i in p)))
                counts = Counter(terminal)
                cap = self.saved[name][mode]["prior_routes"]
                self.assertEqual(len(terminal), cap["splits"])
                self.assertEqual(len(counts), cap["outputs"])
                self.assertEqual(max(counts.values()), 2)
                # Add one bit by ordering the two preimages. Appending the
                # indicator makes the map injective.
                tagged = {(x, int(x in terminal[:j])) for j, x in enumerate(terminal)}
                self.assertEqual(len(tagged), len(terminal))

    def test_fixed_price(self):
        L = nx.laplacian_matrix(self.g, nodelist=range(80)).toarray()
        response = np.linalg.inv(L + np.ones_like(L) / 80)
        for name in ("neutral", "positive"):
            record = self.data[name]
            direct = []
            for row in record["rows"]:
                q = np.zeros(80)
                q[record["sites"]] = row["q"]
                old = response @ q
                d = q[11]
                direct.append(
                    ((old[8] - old[11] + d) ** 2 - (old[8] - old[11]) ** 2) / 18
                )
            control = self.saved[name]["fixed_departure"]
            for obs, key in ((np.mean(direct), "mean_raw"), (max(direct), "peak_raw")):
                lo, hi = control[key]
                self.assertGreater(lo, 0)
                self.assertTrue(lo < obs * 10**9 < hi)
