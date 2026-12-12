"""Reconstruct the finite four-setting sign directly from each report table."""

from collections import Counter
from decimal import Decimal as D, localcontext
from functools import lru_cache
import json
from math import prod
from pathlib import Path
from runpy import run_path
import unittest

HERE = Path(__file__).parent
PARTITION = (
    HERE.parents[1] / "row_26/vacuum_release/resonant/modular/partition/partition.py"
)


@lru_cache(None)
def term(x):
    return -x * x.ln() if x else D(0)


def third(xs, ys):
    return sum(
        y / prod(x - u for j, u in enumerate(xs) if j != i)
        for i, (x, y) in enumerate(zip(xs, ys, strict=True))
    )


def conditional(rows, label, mix, f):
    masses = Counter()
    for z, kind in rows:
        odd = D(0) if kind == "quiet" else D(".5")
        if kind == "pair":
            assert z in ((1, -3, 1), (1, 0, 1))
            odd += mix * (f if z[1] == -3 else f**16) / 2
        masses[label[z], 1] += odd / 10
        masses[label[z], 0] += (1 - odd) / 10
    p = sum(v for (_, k), v in masses.items() if k == 1)
    assert abs(p - D(".4") - mix * (f + f**16) / 10) < D("1e-50")
    return sum(map(term, masses.values())) - term(p) - term(1 - p)


def compare():
    data = json.loads((HERE / "readings.json").read_text())
    code = run_path(str(PARTITION))
    rows = code["instrument"]()
    keys = sorted({z for z, _ in rows})
    count = 0
    both = 0
    signs = []
    with localcontext() as ctx:
        ctx.prec = 60
        f = 1 - 2 * D(data["unit_meter_count"]) / 2**38
        mix = [D(j) / 300 for j in range(4)]
        step = (f + f**16) / 10
        assert D(".19") < step < D(".2")
        t = [s * step for s in mix]
        for seq in code["partitions"](len(keys)):
            labels = dict(zip(keys, seq, strict=True))
            count += 1
            diagonal, balanced, _ = code["criteria"](rows, labels)
            if not balanced:
                continue
            both += int(diagonal)
            c = [conditional(rows, labels, q, f) for q in mix]
            loss = [c[0] - u for u in c]
            assert all(v - u > D(1) / 4000 for u, v in zip(loss, loss[1:]))
            signs.append(third(loss, t))
        erased = dict.fromkeys(keys, 0)
        assert all(abs(conditional(rows, erased, s, f)) < D("1e-50") for s in mix)
    return count, both, len(signs), min(signs), max(signs)


class TestReports(unittest.TestCase):
    def test_all_balanced(self):
        count, both, n, low, high = compare()
        self.assertEqual((count, both), (4140, 296))
        self.assertEqual(n, 1694)
        self.assertGreater(low, 2)
        self.assertGreater(high, low)

    def test_qualified_spherical_control(self):
        radii = [D(k) for k in (100, 99, 98, 97)]
        loss = [10000 - r * r for r in radii]
        self.assertLess(
            third(loss, [x * r for x, r in zip(loss, radii, strict=True)]), 0
        )


if __name__ == "__main__":
    print(compare())
