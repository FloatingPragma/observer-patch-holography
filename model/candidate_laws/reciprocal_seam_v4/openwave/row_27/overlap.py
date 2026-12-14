"""The three observed zero-excess routes need a detour in a convex optical chart."""

from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path
import json

from ..row_28 import expansion as ex

OUT = Path(__file__).with_suffix(".json")
POINTS = [
    (0, 0, 0),
    (120, 0, 20000),
    (866020, 500002, 0),
    (866020, -500002, 0),
    (3727000100, 0, 0),
    (3726000110, 0, 0),
    (3728000090, 0, 0),
]
UNIT = 10**6


def reduction(d):
    assert d[0][4] > 2 and d[4][0] > 2
    for i in (1, 2, 3):
        assert d[i][0] == d[0][i] == 1
        assert d[0][i] + d[i][4] == d[0][4]
    assert all(d[i][j] == d[j][i] == 2 for i, j in combinations((1, 2, 3), 2))
    # u=1-sqrt(3)/2. The endpoint (1/2,1) compares against
    # 1+1/4−2u using 8u−4u²=1. The equal-radius edge increases.
    lo, hi = F(1339745, 10**7), F(1339747, 10**7)
    assert (1 - lo) ** 2 > F(3, 4) > (1 - hi) ** 2
    assert 2 * lo > F(1, 4) and 8 * lo > 1
    for y in (F(0), F(1, 2)):
        assert y * y + 4 * y * hi < ((1 + y) / 2) ** 2
    return str(lo)


def flat(d, points=POINTS):
    radii = {}
    for i, j in combinations(range(7), 2):
        n = d[i][j]
        s = sum((x - y) ** 2 for x, y in zip(points[i], points[j], strict=True))
        assert n == d[j][i] and ((n - 1) * UNIT) ** 2 < s <= (n * UNIT) ** 2
        radii[i, j] = isqrt(s * 10**12)
    upper = max(radii[0, i] + radii[i, 4] + 2 - radii[0, 4] for i in (1, 2, 3))
    assert upper < 134010000000
    return str(F(upper, 10**12))


def read():
    assert ex.digest(ex.archive.PANEL) == ex.PANEL_SHA
    panel = json.loads(ex.archive.PANEL.read_bytes())
    assert tuple(panel["offsets"]) == ex.IDS and min(panel["productive_ticks"]) >= 6
    d = panel["direct_records"]
    return dict(
        panel_sha256=ex.PANEL_SHA,
        receivers=ex.IDS,
        origin_hops=d,
        clock_prefix_end=6,
        routes=[d[0][i] + d[i][4] - d[0][4] for i in (1, 2, 3)],
        optical_max_excess_gt=reduction(d),
        unit="half shortest two-entry interval at observer 0",
        control_millionths=POINTS,
        control_max_excess_lt=flat(d),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
