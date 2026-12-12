import gzip
from fractions import Fraction as F
from itertools import combinations, product
import json
import unittest

from mpmath import mp

from . import measure as m, star


class FourClocks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((m.HERE / "readings.json").read_bytes())

    def test_ancestors(self):
        # Independently trace the midpoint's full backward cone on the raw table.
        table = json.loads(gzip.decompress(m.history.ORDER.read_bytes()))
        nodes = list(map(tuple, table["events_owner_offset_and_version"]))
        graph = [set() for x in nodes]
        for a, b in table["covers_earlier_later_indices"]:
            graph[b].add(a)
        for j, (x, y, _) in enumerate(self.data["first_credited"]):
            past = set()
            stack = [nodes.index(tuple(y))]
            while stack:
                i = stack.pop()
                if i not in past:
                    past.add(i)
                    stack.extend(graph[i])
            self.assertEqual(nodes.index(tuple(x)) in past, j != 1)

    def test_off_boundary(self):
        # Independent roots using the unexpanded trigonometric functions.
        with mp.workdps(70):
            for row in self.data["four_clocks"]["windows"]:
                cert = row["free_clock_inference"]
                T = cert["half_window"]
                a, b = [F(y) for y in cert["cosh_minus_one_strict_bracket"]]

                def g(h):
                    return star.bracketing_laws(T, h)

                self.assertLess(g(mp.acosh(1 + mp.mpf(a.numerator) / a.denominator)), 0)
                self.assertGreater(
                    g(mp.acosh(1 + mp.mpf(b.numerator) / b.denominator)), 0
                )
                self.assertLess(g(mp.mpf(".03")), 0)
                self.assertGreater(g(mp.mpf(".34")), 0)
                self.assertEqual(g(mp.mpf(".05")) > 0, T == 32)

    def test_independent_charts(self):
        # Common tangent geodesics, reconstructed directly from their positions.
        # The flat tetrahedral array uses three equal 120-degree bearings.
        with mp.workdps(35):
            for h in (mp.mpf(0), mp.mpf(".03"), mp.mpf(".05")):
                r = mp.mpf("0.65")
                angular = mp.cos(r * h)
                rays = [(1, 0, 0)] + [
                    (
                        angular,
                        mp.sin(h * r) * mp.cos(2 * j * mp.pi / 3),
                        mp.sin(h * r) * mp.sin(2 * j * mp.pi / 3),
                    )
                    for j in range(3)
                ]
                marks = list(product(range(-32, 33), range(4)))
                C = {k: mp.cosh(k * h) for k in range(-64, 65)}
                mismatch = 0
                for (i, x), (j, y) in combinations(marks, 2):
                    lag = 0 if x == y else (1 if x * y == 0 else 2)
                    if h:
                        chord = sum((a - b) ** 2 for a, b in zip(rays[x], rays[y]))
                        causal = C[j - i] - chord * C[i] * C[j] / 2 >= 1
                    else:
                        causal = (j - i) ** 2 >= r * r * [0, 1, 3][lag]
                    mismatch += causal != (j - i >= lag)
                self.assertEqual(mismatch > 0, h == mp.mpf(".05"))

    def test_volume(self):
        def v(T, h):
            return 2 * mp.log(mp.cosh(h * T / 2)) - mp.tanh(h * T / 2) ** 2

        with mp.workdps(50):
            for h in (mp.mpf(".01"), mp.mpf(".036397")):
                ratio = v(8, h) / v(4, h)
                self.assertGreater(
                    ratio, float(F(self.data["volume"]["minimum_ratio_strict"]))
                )
                self.assertLess(ratio, 16)


if __name__ == "__main__":
    unittest.main()
