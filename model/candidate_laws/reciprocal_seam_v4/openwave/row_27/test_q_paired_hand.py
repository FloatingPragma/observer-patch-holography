"""Two alternative parked-field clock releases on each sharp Q outcome."""

from fractions import Fraction as F

import numpy as np
import pytest

from ...dynamics import Sector
from ..row_26 import free_return
from ..row_26 import q_release as q

OUTWARD = (1597177765, 1597177773)


def test_two_first_stop_hands():
    p, h, panel, ids = q.apparatus()
    assert p.faces["runs"]["level202-r3000"] == (
        "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    g = p.chart
    tap = tuple(p.reg["panels"]["Q"]["tap"])
    bk = h["B"], h["K"]
    assert q.CLOCK == (1597177413, 1597177458)
    assert q.CLOCK in g.boundary[g.index[tap[::-1]]]
    rim = g.boundary[g.index[bk[::-1]]]
    assert OUTWARD[0] in {a for a, _ in rim} and OUTWARD not in rim
    assert q.NAMES == ("AD", "AC", "BD", "BC")
    for i, idx in enumerate(ids):
        labels = dict(zip(panel.owners, panel.words[idx], strict=True))
        labels.update({h[k]: 1 for k in "GKYE"})
        e = q.sharp(h, panel, idx, False)
        for a, b in (q.CLOCK, OUTWARD):
            assert a not in labels and b not in labels
            assert a in g.rows[b] and b in g.rows[a] and e[a, b] == 0
            labels.update({a: 4, b: 0})
        free_return.check_charges(e, labels)
        assert all(d in g.index for d, v in e.items() if v)
        first, z = q.fb.step(g, (e, [F()] * len(g.area)))
        free_return.check_charges(first, labels)
        assert 9 * first[tap] == (0, 2, -2, 0)[i]
        assert 9 * first[bk] == (-9, -13, -13, -17)[i]
        assert (
            first[OUTWARD[0], h["G"]]
            == -first[OUTWARD[0], h["Y"]]
            == (F(4, 9) if i < 2 else 0)
        )
        for edge in (q.CLOCK, OUTWARD):
            a, b = edge
            assert first[edge] == 0
            for x in edge:
                assert all(y > 0 for y in g.rows[x])
                assert sum(first[x, y] for y in g.rows[x] if y not in edge) == 0
            if edge == q.CLOCK:
                assert all(first[x, y] == 0 for x in edge for y in g.rows[x])
            assert all(first[b, y] == 0 for y in g.rows[b])
            # Only one matched contact runs on a copy. The other stays parked.
            hand = Sector([edge], {a: 4, b: 0}, [int(first[edge])])
            assert hand.exterior == (0, 0)
            assert hand.words == ((4, 0), (0, 4)) and hand.fluxes == ((0,), (0,))
            np.testing.assert_allclose(
                [hand.distribution(n)[(0, 4)] for n in range(1, 5)],
                [0.5, 1, 0.5, 0],
                atol=2e-14,
                rtol=0,
            )
            moved = labels.copy()
            assert free_return.release(p, edge, first.copy(), moved) == 0
            assert (moved[a], moved[b]) == (0, 4)
            free_return.check_charges(first, moved)

        # Original vacancy at 7765 gives no clock with the very same field.
        a, b = OUTWARD
        free_return.check_charges(first, {**labels, a: 0})
        assert Sector([OUTWARD], {a: 0, b: 0}, [0]).words == ((0, 0),)
        # On other copies let the field continue without either release.
        assert all(d in g.index for d, v in first.items() if v)
        second, _ = q.fb.step(g, (first, z))
        assert 81 * second[OUTWARD] == 2
        assert 81 * second[q.CLOCK] == (0, 4, -4, 0)[i]
        with pytest.raises(ValueError, match="nonintegral handoff"):
            free_return.release(p, OUTWARD, second.copy(), labels.copy())
