"""Small exact tests of conditional entropy, controls and the saved replay."""

from collections import Counter
from itertools import product
import json
import unittest

from . import loads


class Catalogue(unittest.TestCase):
    def test_sampled_classes(self):
        for n in range(1, 8):
            groups = Counter()
            for w in product(range(3), repeat=n):
                k = tuple(w.count(i) for i in range(3))
                groups[k] += 1
            # All words of one type have equal mass 5**k[1] / 7**n.
            self.assertEqual(sum(m * 5 ** k[1] for k, m in groups.items()), 7**n)
            for k, m in groups.items():
                self.assertEqual(loads.count(k), m)
                # One common random draw gives one word per possible type.
                if max(k) == n:
                    self.assertEqual(m, 1)

    def test_no_reception_across_missing_edge(self):
        ports = [[(0, 1)], [(0, 0)], [], []]
        left = loads.engine.observer_journal(ports, [1, 1, 0, 2], 0)
        right = loads.engine.observer_journal(ports, [1, 1, 2, 0], 0)
        self.assertEqual(left, right)
        self.assertEqual(loads.decode(left), {0: 1, 1: 1})

    def test_repeated_origin_refused(self):
        j = loads.engine.observer_journal([[(0, 1)], [(0, 0)]], [2, 0], 0)
        j["versions"][0]["deliveries"][0]["readings"].append([1, 0])
        with self.assertRaises(AssertionError):
            loads.decode(j)

    def test_complete_replays(self):
        receipt = json.loads((loads.HERE / "receipts.json").read_text())
        self.assertEqual(loads.result(None), receipt)

    def test_inapplicable_revelation_rejected(self):
        with self.assertRaises(AssertionError):
            loads.bound(loads.CENSUS // 2)
