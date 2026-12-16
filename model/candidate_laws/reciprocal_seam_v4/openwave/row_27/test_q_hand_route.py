"""One neutral hand on separate copies of the Level 202 r3000 Q release.

After sharp closure, park faces for nine supplied whole exchanges or hold
the original placement. Count afresh from the matched field launch. The
route changes preparation records and exposure. It supplies neither two
simultaneous hands nor timing within a field write. After the first field
record freeze faces and read upper arrival at the known vacant peer 7773.
"""

from fractions import Fraction as F
from itertools import pairwise

import pytest

from ...dynamics import Sector, swap_term
from ..row_26 import free_return, q_release


def test_one_upper_moved_with_every_charge_and_field_restored():
    p, h, panel, ids = q_release.apparatus()
    assert p.faces["runs"]["level202-r3000"] == (
        "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    path = [1597170000 + i for i in (7413, 7415, 7412, 7456, 7432, 7764, 7767, 7765)]
    origin, target, peer = path[0], path[-1], 1597177773
    assert origin == q_release.CLOCK[0]
    ports = {r[0]: r[1:4] for r in p.reg["local_rows"]}
    for a, b in pairwise([*path, peer]):
        assert a in ports[b] and b in ports[a]
    for i in ids:
        field = q_release.sharp(h, panel, i, False)
        labels = dict.fromkeys([*path, peer], 0)
        labels.update(zip(panel.owners, panel.words[i], strict=True))
        labels.update({h[k]: 1 for k in "GKYE"})
        labels[origin] = 4
        free_return.check_charges(field, labels)
        moved, e = labels.copy(), field.copy()
        for j in (*range(7), 5, 4):
            a, b = path[j : j + 2]
            t = swap_term(moved[a], moved[b], e[a, b])
            moved[a], moved[b] = t.left, t.right
            e[a, b], e[b, a] = t.flux, -t.flux
            free_return.check_charges(e, moved)
        assert moved == labels | {origin: 0, target: 4}
        assert all(e[d] == field[d] for d in e.keys() | field.keys())

        zero = [F()] * len(p.chart.area)
        first, magnetic = q_release.fb.step(p.chart, (e, zero))
        assert (first, magnetic) == q_release.fb.step(p.chart, (field, zero))
        assert first[target, peer] == 0
        for arm in (labels, moved):
            free_return.check_charges(first, arm)
            pair = {u: arm[u] for u in (target, peer)}
            sector = Sector([(target, peer)], pair, [0])
            assert sector.exterior == (0, 0)
            rates = [sector.distribution(n).get((0, 4), 0) for n in range(1, 5)]
            expected = [0.5, 1, 0.5, 0] if arm[target] == 4 else [0] * 4
            assert rates == pytest.approx(expected, abs=1e-14, rel=0)
