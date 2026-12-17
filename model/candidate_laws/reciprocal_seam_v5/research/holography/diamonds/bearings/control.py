"""Exact interval chart after changing a single station threshold, for comparison only."""

import json
from itertools import combinations

from flint import arb, ctx

from .. import order
from .read import HERE, verify


def chart():
    one = arb(1)
    gamma = -one / arb(5).sqrt()
    k = ((1 + 2 * gamma) / 3).sqrt()
    y = (1 - k * k).sqrt()
    width = (2 - 2 * gamma).sqrt()
    assert k + width < arb(189) / 100
    assert 1 - (2 - k) ** 2 / 2 < -arb(6424) / 10000
    rays = [
        (k, y, 0),
        (k, -y / 2, y * arb(3).sqrt() / 2),
        (k, -y / 2, -y * arb(3).sqrt() / 2),
    ]
    length = arb(3727121) / 1000
    d = arb(6278804) / 1000
    e = arb(439408) / 100
    x = (d * d + length * length - e * e) / (2 * length)
    u = -arb(945) / 1000
    v = ((arb(995) / 1000) ** 2 - u * u).sqrt()
    w = (1 - gamma * gamma).sqrt()
    return [
        (0, 0, 0),
        *[tuple(arb(996) * t / 1000 for t in ray) for ray in rays],
        (length, 0, 0),
        (length + u, v, 0),
        (length + gamma * u - w * v, gamma * v + w * u, 0),
        (x, (d * d - x * x).sqrt(), 0),
    ]


def dist2(a, b):
    return sum((arb(x) - y) * (arb(x) - y) for x, y in zip(a, b, strict=True))


def control():
    assert __debug__
    record = json.loads((HERE / "receipt.json").read_text())
    assert verify(record["archive"]) == record["check"]
    base = json.loads((HERE.parent / "certificate.json").read_text())
    assert base["manifest_sha256"] == record["archive"]["manifest_sha256"]
    assert base["receivers"] == record["archive"]["keys"]
    stops = base["stops"]
    ticks = {(i, j): t for i, j, t, _ in base["fit"]["thresholds_and_squared_ranges"]}
    assert len(ticks) == 28 and ticks[0, 6] == 3729
    with ctx.workprec(160):
        points = chart()
        m = arb(3) / 1000
        changed = []
        for i, j in combinations(range(8), 2):
            t = ticks[i, j]
            d = dist2(points[i], points[j]).sqrt()
            if d < t - 1:
                changed.append([i, j, t, t - 1])
                t -= 1
            assert t - 1 + m < d < t - m, (i, j, t, d)
            if j == 7:
                assert t - 1 > order.EMISSION
        for p, n in zip(points, [*stops, order.EMISSION], strict=True):
            assert dist2(p, points[0]) < (order.PARENT - n - 1) ** 2
        assert max(stops) ** 2 * 5000 < 2 * order.HORIZON
        assert changed == [[0, 6, 3729, 3728]]
    more = sum(max(0, 1 + min(stops[i], stops[j] - 3728)) for i, j in ((0, 6), (6, 0)))
    return {
        "windows": len(ticks),
        "control_only": changed,
        "additional_ordered_pairs": more,
        "min_window_clearance_above": "3/1000",
    }


if __name__ == "__main__":
    print(control())
