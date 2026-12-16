"""Exact Gauss reduction, reduced data panels and an invisible two-visit change."""

from collections import defaultdict
from fractions import Fraction as F
import json

from . import exterior_zero as ex

hf = ex.hf


def test_all_launch_and_increment_weights():
    record = ex.report()
    assert json.loads(ex.OUT.read_text()) == record
    panel = hf.Panel()
    taps, phi = ex.ports(panel)
    assert len(taps) == 11 and len(phi) == 13
    assert sum(map(abs, taps.values())) == 168
    assert len(record["exterior"]) == 9
    data = record["increments"]
    assert data["l1"] == ["145/2", "145/2", "132"]
    assert 145 * F(1, 290) == F(1, 2)
    assert (264 + F(168, 9)) * F(1, 290) < 1
    reference = json.loads(hf.OUT.read_text())["cases"]
    for key, jumps, counts in [
        ("with_jumps", (3, -3), [1, 7, 1]),
        ("without_jumps", None, [5, 14, 5]),
    ]:
        active = data[key]
        assert list(map(len, active)) == counts
        assert {hf.LINKS[i] for i in active[0]} <= taps.keys()
        for label, case in reference.items():
            name = label.split()[0]
            rows = [list(map(F, r)) for r in case["increments"][:3]]
            w = F(case["work"])
            first, q = ex.exterior(panel, name, rows[0])
            limited = [
                [x if i in keep else F() for i, x in enumerate(row)]
                for row, keep in zip(rows[:3], active, strict=True)
            ]
            assert ex.infer(panel, limited, first, q, jumps) == w


def test_same_exterior_absolute_readings_through_visit_two():
    # Differences of launches with the same two bookings. A constant in z
    # can be removed on a closed chart to preserve the total magnetic flux.
    panel = hf.Panel()
    g = panel.chart
    edges = set(g.boundary[panel.hidden])
    all_ends = set().union(*panel.pairs)
    assert all(all_ends.intersection(e) for e in edges)
    field = defaultdict(F)
    for e in edges:
        hf.add(field, e, -1)
    assert all(
        sum(field[v, w] for w in g.rows[v] if w > 0) == 0 for e in edges for v in e
    )
    assert all(field[e] == 0 for e in hf.LINKS)

    def curl(i):
        return F(sum(field[e] for e in g.boundary[i]), 9 * g.area[i])

    h = [F(i == panel.hidden) for i in range(len(g.area))]
    z = [x + curl(i) for i, x in enumerate(h)]
    changed = []
    inc = []
    for n in (1, 2, 3):
        z = [x - curl(i) for i, x in enumerate(z)]
        increments = defaultdict(F)
        for i, x in enumerate(z):
            if x:
                for e in g.boundary[i]:
                    hf.add(increments, e, x)
        inc.append([increments[e] for e in hf.LINKS])
        for e, x in increments.items():
            field[e] += x
        if n < 3:
            assert z == h and not any(inc[-1])
            changed.append(
                sum(
                    j * (2 * field[e] - increments[e])
                    for e, j in zip(panel.pairs, (3, -3), strict=True)
                )
            )
    assert inc[-1][hf.YX] == F(-1, 9)
    assert changed[0] - changed[1] == -12
    rows, work = hf.replay(panel, "I")
    first, q = ex.exterior(panel, "I", rows[0])
    shifted = [
        [a + b for a, b in zip(x, y, strict=True)]
        for x, y in zip(rows[:3], inc, strict=True)
    ]
    assert ex.infer(panel, shifted, first, q) == work - 12 * hf.pw.CHI
