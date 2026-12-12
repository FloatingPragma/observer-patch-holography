"""Read the published exchange lists as permutations and reprice the whole path."""

from itertools import product
import json
import unittest

import numpy as np

from . import compare as c

CASES = json.loads((c.HERE / "branch.json").read_text())["cases"]


def price(q, closing):
    leg = q[:, :10].sum(axis=1)
    main = np.cumsum(q[:, :10], axis=1) + closing - leg[:, None]
    outside = np.cumsum(q[:, 10:], axis=1) + leg[:, None]
    assert np.all(outside[:, -1] == 0)
    return (main**2).sum(axis=1) + (outside**2).sum(axis=1) + leg**2


class TestBranch(unittest.TestCase):
    def test_routes(self):
        for case in CASES:
            b = case["return_thirds"]
            p = "NP".index(case["source"])
            raw = []
            for i in range(3):
                for weak in product(range(3), repeat=3):
                    q = [1] * 9
                    for j, k in enumerate(weak):
                        q[3 * j + k] = 0 if (j == i) ^ bool(p) else -3
                    raw.append(q)
            tally = []
            for h in range(10):
                v = np.c_[
                    np.insert(raw, h, 0, axis=1), np.full(81, -3 * p), np.zeros((81, 7))
                ]
                initial = price(v, b + 3 * p)
                destination = np.zeros_like(v)
                d = h if h <= 3 else 0
                target = [14 + d, 13 + d, 12 + d] + [i for i in range(10) if i != h][3:]
                destination[:, target] = raw
                destination[:, 10] = -3 * p
                change = price(destination, b + 3 * p) - initial
                admitted = change <= 0
                tally.extend(admitted.reshape(3, 27).sum(axis=1))
                route = case["exchange_edges"][min(h, 4)]
                self.assertEqual(bool(route), bool(admitted.any()))
                label = np.arange(18)
                for edge in route:
                    a, both = (
                        (0, 10)
                        if edge == 10
                        else ((edge, edge + 1) if edge < 10 else (edge - 1, edge))
                    )
                    label[[a, both]] = label[[both, a]]
                    self.assertTrue(
                        np.all(
                            price(v[:, label], b + 3 * p)[admitted] <= initial[admitted]
                        )
                    )
                if route:
                    self.assertEqual(
                        label[target].tolist(), [j for j in range(10) if j != h]
                    )
                    self.assertEqual(label[10], 10)
                    np.testing.assert_array_equal(v[:, label], destination)
            self.assertEqual(tally, case["admitted_per_27"])
            self.assertEqual(sum(tally), case["admitted_of_810"])
            for duty, key in ((2, "full"), (1, "half")):
                H = c.release.app.finite(p, duty, -3 * p)
                block = H[:15, :15] + H[:15, 15:][:, ::-1]
                u = np.linalg.eigh(block)[1][:, 0]
                prob = np.r_[u, u[::-1]] ** 2 @ tally / 54
                lo, hi = case["rate_x1e10"][key]
                self.assertTrue(lo <= prob * 1e10 <= hi)
