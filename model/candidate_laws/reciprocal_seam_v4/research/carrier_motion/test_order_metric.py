"""Independent checks of the recorded comparison and supplied witnesses."""

import json
from decimal import ROUND_CEILING, localcontext
from decimal import Decimal as D
from fractions import Fraction as F
from itertools import combinations

import pytest

from . import order_metric as om


def test_pins_and_record():
    run = om.run()
    assert run == json.loads((om.HERE / "order_metric.json").read_bytes())
    assert run["measured_volume"] is run["measured_light_time"] is None
    assert run["archive"]["Y"]["arrivals"][:4] == [5475, 5474, 5476, 5474]


def test_broken_chain():
    _, panel, _, _ = om.archive()
    panel["direct_records"][6][0] -= 1
    with pytest.raises(AssertionError):
        om.links(panel)


def test_threshold_from_area():
    # The aperture is twice triangle area divided by the length of its base.
    # Integer formula independent of the projection weight.
    c = om.run()["bounds"]
    for m in [510000, 525900, 530686, 530687, 550000]:
        b = F(m, 10**6)
        height_squared = (2 * b * 1492) ** 2 / (1492**2 + (1000 * b) ** 2)
        assert (height_squared > 1) == (
            b * b > F(c["common_unit_common_epoch_infimum_z_squared"])
        )
        assert (height_squared > 1) == (m >= 530687)


def test_witnesses():
    # Parse receipt alone. Check Y including every recorded central comparison,
    # all three omissions and both independent origin incomparabilities.
    receipt = json.loads((om.HERE / "order_metric.json").read_bytes())
    archive = receipt["archive"]
    panel = json.loads((om.ARCHIVE / "slice202/ranges.json").read_bytes())
    checks = []
    with localcontext() as ctx:
        ctx.prec = 54

        def number(value):
            n = F(value)
            return D(n.numerator) / D(n.denominator)

        def distance(p, q):
            return sum((x - y) ** 2 for x, y in zip(p, q, strict=True)).sqrt()

        def count(value):
            return int(value.to_integral_value(rounding=ROUND_CEILING))

        for row in receipt["supplied_witnesses"]:
            z = number(row["z"])
            pts = [
                (0, 0, 0),
                ("0.53", ".847", 0),
                (".53", "-.645", z),
                (".53", "-.645", -z),
                ("3727.27", 0, 0),
                ("3726.528", ".67", 0),
                ("3728.002", "-.681", 0),
            ]
            pts = [list(map(D, p)) for p in pts]
            x = list(map(D, ["4561.776", "4314.548", "0"]))
            t, *y = map(number, row["event"])
            epochs = list(map(number, row["home_offsets"]))
            assert distance(x, y) > abs(t - 3000)
            for i, j in combinations(range(7), 2):
                for sign in [-1, 1]:
                    assert (
                        count(distance(pts[i], pts[j]) + sign * (epochs[i] - epochs[j]))
                        == panel["direct_records"][i][j]
                    )
            assert all(
                distance(x, p) > abs(3000 - epochs[i])
                and distance(y, p) > abs(t - epochs[i])
                for i, p in enumerate(pts)
            )
            assert [
                count(distance(x, p) + 3000 - epochs[i]) for i, p in enumerate(pts)
            ] == archive["X"]["arrivals"]
            hits = [count(distance(y, p) + t - epochs[i]) for i, p in enumerate(pts)]
            assert hits == row["predicted"]
            checks.append(
                [
                    a - b
                    for a, b in zip(hits[:4], archive["Y"]["arrivals"][:4], strict=True)
                ]
            )
            assert hits[4] < archive["Y"]["arrivals"][4]
            a, b, c = pts[2], pts[3], pts[4]
            assert abs((a[1] * b[2] - a[2] * b[1]) * c[0]) / 6 == number(row["volume"])
    assert checks == [
        [0] * 4,
        [0] * 4,
        [0, 1, 0, 0],
        [0, 0, -1, 0],
        [0, 0, 0, 1],
        [0] * 4,
    ]
