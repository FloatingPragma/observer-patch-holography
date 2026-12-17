"""Independent trigonometry and shared rounding check on the trial reading."""

import json
from math import atan, cos, sin

from . import curved as c
from . import survey as s


def test_response():
    r = c.result()
    assert r == json.loads((s.HERE / "curved.json").read_text())
    y = atan(1 / 7)
    for a in range(10):
        for b in range(a + 1, 11):
            for k in range(a + 1, b):
                want = (cos((2 * k - a - b) * y) - cos((b - a) * y)) / sin((b - a) * y)
                assert abs(want - float(c.weight(a, k, b))) < 1e-14


def test_one_threshold():
    y = atan(1 / 7)
    right = [(0, 0), (1, 2), (4, 8), (8, 16)]
    N = 1000
    totals = [0] * 5
    for i in range(N):
        u = (i + 0.5) / N
        assert c.prefix_count(right, 20, u, 0) == 4
        vals = [c.prefix_count(right, h, u, y) for h in (0, 1, 4, 9, 20)]
        assert vals == sorted(vals)
        totals = [v + w for v, w in zip(totals, vals, strict=True)]
    for j, t in enumerate(totals):
        target = sum((50 / 49) ** k for k, _ in right[:j]) / (7 * y)
        assert abs(t / N - target) <= 1 / N
