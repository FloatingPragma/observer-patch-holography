"""Same order requiring three spatial axes, different proper volumes."""

from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

from ..slice202 import ranges_space as order
from .volume_glue import records

OUT = Path(__file__).with_suffix(".json")
LOW, HIGH = 510, 550
REPEATS = 6


def placement(z):
    points = order.SPACE.copy()
    points[2:4] = [(530, -645, z), (530, -645, -z)]
    return points


def square(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b, strict=True))


def verify(panel, z):
    pts = placement(z)
    for i, j in combinations(range(7), 2):
        d = panel["direct_records"][i][j]
        assert panel["direct_records"][j][i] == d
        assert ((d - 1) * 1000) ** 2 < square(pts[i], pts[j]) < (d * 1000) ** 2
    for i, t in enumerate(panel["extra_home"]["arrivals"]):
        d = t - order.EMISSION
        assert d - 1 >= order.EMISSION
        assert ((d - 1) * 1000) ** 2 < square(pts[i], order.HOME) < (d * 1000) ** 2
    # The static tetrahedron uses C, B, N2, N3 with base CB in the x direction.
    volume = F(pts[4][0] * abs(pts[2][1]) * 2 * z, 6 * 1000**3)
    time = F(4 * REPEATS * z, 1000)
    threshold = 13
    assert abs(time - threshold) > F(19, 100)
    return dict(
        positions_milli=pts,
        volume=str(volume),
        return_ticks=str(time),
        by_tick_13=time <= threshold,
    )


def read():
    d, panel, _ = records()
    order.check(panel)
    cases = [verify(panel, z) for z in (LOW, HIGH)]
    assert cases[0]["by_tick_13"] and not cases[1]["by_tick_13"]
    return dict(
        manifest_sha256=d["manifest_sha256"],
        panel_sha256=d["panel_sha256"],
        receivers=panel["offsets"],
        extra_origin=panel["extra_home"]["origin"],
        first_receipts=panel["extra_home"]["arrivals"],
        extra_position_milli=order.HOME,
        extra_time=order.EMISSION,
        tetrahedron=[panel["offsets"][i] for i in (0, 4, 2, 3)],
        control="supplied stationary flat placements on seven histories plus one home",
        round_trips=REPEATS,
        cases=cases,
        ratio=str(F(HIGH, LOW)),
        measured_echo=None,
        measured_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
