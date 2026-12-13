"""Independent integer work table and signed native control."""

from fractions import Fraction as F
from itertools import combinations
import json

from model.candidate_laws.reciprocal_seam.electric import ElectricField, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.pair.recoil import (
    measure as m,
)

R = json.loads(m.OUT.read_text())


def test_all_costs():
    assert m.run() == R
    # Enumerate colour placements. Branch flows are fixed by outward
    # sums. Loop flows are the centred cumulative sums of the remaining cuts.
    table = []
    sites = set(range(10))
    for colours in combinations(range(10), 6):
        for lowers in combinations(sorted(sites - set(colours)), 2):
            q = [1 if i in colours else -3 if i in lowers else 0 for i in range(10)]
            branches = [q[6] + q[7], q[7], q[8], q[9]]
            for j, i in enumerate([0, 6, 2, 3]):
                q[i] += branches[j]
            loop = [sum(q[: i + 1]) for i in range(6)]
            assert loop[-1] == 0
            table.append(
                (
                    6 * sum(x * x for x in loop + branches) - sum(loop) ** 2,
                    0 not in lowers,
                )
            )
    lost = [w for w, missing in table if missing]
    assert len(lost) == 1008 and min(lost) == 53 and lost.count(53) == 4
    assert min(table)[0] == 36 and max(table)[0] == 483
    assert F(R["minimum_absolute_mismatch"]) == F(53 - 36, 216)
    assert (483 - 36 + 17) ** 2 < 5 * 216**2


def test_powered_control():
    pair = json.loads(m.pair.OUT.read_text())
    app = pair["apparatus"]
    edges = [tuple(e) for e in app["edges"]]
    release = pair["records"][-1]
    field = ElectricField(
        edges, dict(zip(edges, map(F, release["links"]))), faces=[app["face"]]
    )
    labels = dict(zip(app["sites"], release["stocks"]))
    assert field.enclosed([R["owner"]]) == -3
    for x, y, delta, *_ in R["powered_control"]:
        prior = field.read(x, y)
        t = swap_term(labels[x], labels[y], prior)
        labels[x], labels[y] = t.left, t.right
        field.apply_term(x, y, t)
        assert field.read(x, y) - prior == delta
    assert field.enclosed([R["owner"]]) == 1
    total = sum(field.read(*e) ** 2 for e in edges) / 36
    field.step()
    assert total == F(23, 72)
    b = field._magnetic[tuple(app["face"])]
    assert b == F(-4, 3) and total - b**2 / 24 == F(53, 216)
