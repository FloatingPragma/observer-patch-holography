"""Read the late terms independently and test the paired prediction."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

from . import q_conserved as c


def test_late_rows():
    data = json.loads(c.OUT.read_bytes())
    assert json.loads(json.dumps(c.report(), default=str)) == data
    assert tuple(map(F, data["changed_AD_BC_U_L"])) == (38, F(427, 54))
    p, _, s, _ = c.q.apparatus()
    g = p.chart
    # Direct evolution of the difference instead of differencing two histories.
    # Use the two signed launch links alone.
    for row in data["pairs"].values():
        x, y = map(F, row["dx_dy"])
        a, b = -2 * (x + y), 2 * (y - x)
        e = defaultdict(F)
        for d, amount in zip(s.edges[1:], (a, b), strict=True):
            c.q.fb.add(e, d, amount)
        path = c.history(g, e, 4)
        assert all(d in g.index for d, v in path[-1][0].items() if v)
        assert path[1][0][tuple(data["Q"])] == F(2, 9) * x
        assert path[2][0][tuple(data["R"])] == F(2, 81) * y
        for state, key, target in (
            (path[3], "late_U", a * a + b * b),
            (c.difference(path[4], path[3]), "late_L", (a * a + b * b) / 6 + a * b / 9),
        ):
            parts = list(map(F, row[key]))
            assert (
                sum(c.q.fb.density(g, i, state) for i in range(len(g.area)))
                == sum(parts)
                == target
            )
            assert sum(parts[:2]) != target


def test_independent_means_and_margin():
    rows = json.loads(c.OUT.read_bytes())["pairs"]
    for row in rows.values():
        x, y = map(F, row["dx_dy"])
        for a, b in product((F(-1, 3), F(1, 3)), repeat=2):
            u = sum(map(F, row["late_U"])) + a
            lag = sum(map(F, row["late_L"])) + b
            assert abs((9 * lag - u) / 8 - x * x) <= F(10, 24)
            assert abs((2 * u - 9 * lag) / 8 - y * y) <= F(11, 24)

    for odds in [(1, 1, 1, 1), (1, 2, 2, 1), (0, 1, 3, 0), (12, 5, 4, 1), (1, 0, 0, 0)]:
        p = [F(t, sum(odds)) for t in odds]

        def half(key, p=p):
            return sum(
                p[i] * p[j] * sum(map(F, rows[c.q.NAMES[i] + "-" + c.q.NAMES[j]][key]))
                for i, j in c.PAIRS
            )

        t = half("late_U") / 8
        s = 9 * half("late_L") / 8
        assert s - t == p[1] + p[2] - (p[1] - p[2]) ** 2
        assert 2 * t - s == p[0] + p[3] - (p[0] - p[3]) ** 2
