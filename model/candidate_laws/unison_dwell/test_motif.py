"""Exact gate enumeration, finite entropy identity and a small live receipt replay."""
from itertools import product
import json
import math
from pathlib import Path
import unittest

import numpy as np

from ..chime import sphere
from ..unison import candidate, observer
from . import motif
from .law import Dwell


class MotifTests(unittest.TestCase):
    def test_every_legal_background_and_sign(self):
        # Slot numbers follow motif.slot_order. Enumerate the actual load gate,
        # including both orderings of the disjoint terminal contacts.
        mid = np.array([[0, 0, 2, 0, 0]]).T
        left = np.array([[1, 0, 1, 1, 0]]).T
        right = np.array([[2, 2, 3, 1, 0]]).T
        for base, odd in [(0, 1), (1, 0), (1, 2), (2, 1)]:
            for start in range(4):
                counts = [0] * 4
                moved = [0] * 2
                for signs in product(range(2), repeat=3):
                    initial = np.full(4, base, dtype=np.uint8)
                    initial[start] = odd
                    result = initial.copy()
                    codes = sphere._pass(result, [mid, left, right], np.array(signs))
                    other = initial.copy()
                    sphere._pass(other, [mid, right, left], np.array(signs))
                    self.assertEqual(result.tolist(), other.tolist())
                    counts[result.tolist().index(odd)] += 1
                    for s, home in enumerate([0, 2]):
                        c = int(codes[home, 1])
                        moved[s] += c // 27 != c // 3 % 3
                self.assertEqual(counts, motif.enumerate_signs(start))
                self.assertEqual(moved, [sum(counts[:2]) // 2, sum(counts[2:]) // 2])

    def test_completion_identity_and_dropped_outcome(self):
        for p in [0, 0.25, 0.5, 0.75, 1]:
            r = motif.stock(p)
            prob = (1 - p, p / 2, p / 2)
            d = (2, 1, 1)
            self.assertAlmostEqual(r["inside_nats"], -sum(x * math.log(x) for x in prob if x))
            self.assertAlmostEqual(r["outside_nats"], sum(x * math.log(k) for x, k in zip(prob, d)))
            self.assertAlmostEqual(r["inside_nats"] + r["outside_nats"] + r["slack_nats"],
                                   math.log(sum(d)))
            self.assertEqual(r["slack_nats"] == 0, p == 0.5)
        self.assertGreater(math.log(3) - motif.stock(0.5)["inside_nats"], 0)

    def test_receivers_and_tamper(self):
        meter = Dwell()
        log, data, book = candidate.simulate(1, 1802, meter=meter, lab=meter)
        reference = json.loads(Path(motif.__file__).with_suffix(".json").read_text())["runs"][0]
        for who in (0, 79):
            recovered, _, _, receipt = observer.delivered(log, data, book, who, corner_bundle=True)
            self.assertEqual(receipt["receiver"], who)
            self.assertEqual(list(motif.motifs(recovered)), reference["motifs"])
            self.assertEqual(reference["motifs"][0]["homes"], [22, 76, 23, 21])
        changed = dict(data, lab=data["lab"].copy())
        changed["lab"][0, 0, 0] ^= 1
        with self.assertRaises(ValueError):
            observer.delivered(log, changed, book, 0, corner_bundle=True)

    def test_no_active_comparison(self):
        self.assertEqual(list(motif.sites({"stop_flags": [2]})), [])


if __name__ == "__main__":
    unittest.main()
