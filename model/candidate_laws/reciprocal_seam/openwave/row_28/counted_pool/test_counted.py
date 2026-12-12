"""Independent small finite controls for the counted terminal comparison."""

from fractions import Fraction as Q
from functools import cache
import gzip
from itertools import product
import json
import math
import unittest

import numpy as np
from . import counted as c


class Counted(unittest.TestCase):
    def test_competition(self):
        # Exhaust every load word on a simple cubic graph. Find maximum
        # matching independently by deleting the first vertex or each incident pair.
        links = np.array([[i ^ d for d in (1, 2, 4)] for i in range(8)])
        active = loss = 0
        for word in product(range(3), repeat=8):
            used, missing = c.opposite(np.array(word), links)

            @cache
            def maximum(mask):
                if not mask:
                    return 0
                i = mask.bit_length() - 1
                tail = mask ^ (1 << i)
                k = maximum(tail)
                for j in links[i].tolist():
                    if (tail >> j) & 1 and abs(word[i] - word[j]) == 2:
                        k = max(k, 1 + maximum(tail ^ (1 << j)))
                return k

            self.assertLessEqual(2 * maximum(255) + int(missing.sum()), int(used.sum()))
            weight = 5 ** word.count(1)
            active += weight * int(used.sum())
            loss += weight * int(missing.sum())
        self.assertEqual(Q(active, 8 * 7**8), Q(254, 2401))
        self.assertGreaterEqual(Q(loss, 8 * 7**8), Q(2592, 823543))

    def test_fixed_geometry(self):
        # Changed preparation, same physical mouths. Admit just 0 ↔ 3
        # with the lower endpoint proposing first in every family.
        with np.load(c.RUNS / "level1-seed2026120113.npz") as archive:
            links = archive["neighbors"].astype(int)
            mouths = archive["mouths"].astype(int)
        n = len(links)
        single = np.ones(n, dtype=int)
        changed = single.copy()
        changed[::4], changed[3::4] = 0, 2
        self.assertEqual(c.opposite(single, links)[0].sum(), 0)
        self.assertEqual(c.opposite(changed, links)[0].sum(), n // 2)
        raw = gzip.decompress((c.RS / "coupled/tables.bin.gz").read_bytes())
        frame = np.frombuffer(raw, np.uint8, 20736, offset=8).reshape((12,) * 4)
        for a in range(0, n, 4):
            for i, j in [(a, a + 3), (a + 3, a)]:
                s = links[i].tolist().index(j)
                self.assertLess(frame[tuple(sorted(mouths[i])) + (mouths[i, s],)], 60)
        self.assertEqual(set(c.COUNTS[[0, 1, 25, 2]]), {0, 1, 2, 11})
        self.assertLess(math.log(4) / 4, c.P)
        self.assertGreater(math.log(8) / 4, c.P)

    def test_detector(self):
        # Two equal inputs versus two deterministic, distinct readings at
        # the same setting and count. The arithmetic pads both upper bounds.
        def fourth(y):
            return (int(c.moment(np.array(y).reshape(2, 1, 2)).max()) / c.D**2) ** 4

        self.assertAlmostEqual(fourth([0.5, 0.5, 0.5, 0.5]), 1, places=6)
        self.assertAlmostEqual(fourth([0, 0, 1, 1]), 2, places=6)

    def test_receipt(self):
        x = json.loads((c.HERE / "counted.json").read_text())
        factors = x["fourth_moment_factor_ceil_times_10m_and_chart"]
        cut = x["cut_including_halo_births"]
        bounds = c.bounds(factors["held"], factors["formed"], cut)
        for name, value in bounds.items():
            self.assertEqual(x[name], value)
        self.assertLess(
            bounds["ceilings"]["selected_1"]["eligible_pool_nats_ceil_per_owner"], c.P
        )
        self.assertGreater(
            bounds["ceilings"]["selected_2"]["eligible_pool_nats_ceil_per_owner"], c.P
        )
        self.assertGreater(cut["grants"] * math.log(157) / cut["owners"], c.P)
        self.assertGreater(1245.443, 55.36**2 * 0.406340)
        self.assertGreater(1245.443, 60.93**2 * 0.335455)
        self.assertGreater(
            math.log(4.16) / 4 + 127 / 2401 * math.log(11.08 / 4.16), c.P
        )
