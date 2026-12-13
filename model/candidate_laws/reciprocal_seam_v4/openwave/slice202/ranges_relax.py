"""Exact stationary order-preserving witnesses and their extra causal pairs."""

from fractions import Fraction as F
import json
from pathlib import Path

from . import ranges_limit as source
from . import ranges_space as space
from .ranges import require

# In each example the seven receivers are followed by the R and S homes.
# One thousand integer units per local count, all epochs zero.
PLANE = (
    (0, 0),
    (10, 990),
    (998, 0),
    (400, -900),
    (3727005, 0),
    (3726007, 0),
    (3728003, 0),
    (-5472968, 64664),
    (-2453513, 959149),
)
SPACE = (
    (0, 0, 0),
    (10, 840, 520),
    (998, 0, 0),
    (10, 840, -520),
    (3727005, 0, 0),
    (3726007, 0, 0),
    (3728003, 0, 0),
    (-5472748, 117256, 0),
    (-2453669, 677511, 677511),
)


def cost(points, ref, receipts):
    require(len(set(points)) == len(points) == 9, "distinct stations and homes")
    panel = points[:7]
    require(
        [[space.delay(x, y) for x in panel] for y in panel] == ref["direct_records"],
        "wrong receiver order",
    )
    extra = []
    for row, p in zip(receipts, points[7:], strict=True):
        for i, (q, t) in enumerate(zip(panel, row["arrivals"], strict=True)):
            first = space.delay(p, q)
            require(1 <= first <= t, "lost dependency")
            for k in range(first, t):
                extra.append(
                    dict(
                        origin=row["origin"],
                        receiver=ref["offsets"][i],
                        chart_precedes_count=k,
                        actual_first=t,
                    )
                )
    return extra


def bound(ref, row):
    # Test that all required comparisons, including both neighbours along
    # each count-offset diagonal used for incomparability, exist.
    d, h = ref["direct_records"], ref["productive_ticks"]
    a, u, v, w, b = row["arrivals"][:5]
    n = a - 1
    gap = d[0][4]
    require(u == w == n and v == n + 2 and b == n + gap - 1, "R split")
    require(d[0][2] == 1 and d[1][3] == 2, "local thresholds")
    for i in (1, 3):
        require(d[i][4] == gap - 1 and d[0][i] == 1, "supplier range")
        require(5 <= n <= h[0] - 5 and n + 4 <= h[i], "adjacent clock sample")
    require(
        1 <= b - 2 - gap and b - 2 + gap <= h[0] and b + 1 <= h[4], "interior B bracket"
    )
    # Every trial with at most one extra pair keeps C(1) outside R's
    # causal past and B(b-2) outside its causal future.
    r = F(n - 1, 2)
    k = gap + 2 - (b - a)
    q = 2 * k * (F(1, gap - 1) + 1 / r)
    require(0 < k < gap - 1 and q < F(8, 100) ** 2, "angular margin")


def read():
    ref = json.loads(source.PANEL.read_bytes())
    report = json.loads(source.RECORD.read_bytes())
    source.check(report, ref)
    space.check(ref)
    rows = report["receipts"]
    bound(ref, rows[0])
    planar, spatial = (cost(pts, ref, rows) for pts in [PLANE, SPACE])
    require(len(planar) == 2 and len(spatial) == 1, "attained minima")
    sizes = [n + 1 for n in ref["productive_ticks"]]
    events = sum(sizes) + 2
    ordered = ref["record_order"]["ordered"] + sum(
        count - received
        for row in rows
        for count, received in zip(sizes, row["arrivals"], strict=True)
    )
    return dict(
        events=events,
        unordered_pairs=events * (events - 1) // 2,
        actual_comparable_pairs=ordered,
        two_spatial_dimensions=planar,
        three_or_more_spatial_dimensions=spatial,
    )


if __name__ == "__main__":
    out = Path(__file__).with_suffix(".json")
    result = read()
    require(result == json.loads(out.read_bytes()), "changed order comparison")
    print(json.dumps(result, indent=2))
