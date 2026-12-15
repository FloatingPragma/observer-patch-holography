"""Independent finite supports, two actual colour names, and controls."""

import json

import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector
from . import gap_witness as g
from .escape_work import orders
from . import relative_opening as r

REF = json.loads(g.OUT.read_bytes())


def low(pilots):
    a, b, x, y = np.array(pilots) / g.SCALE
    m = (a + b) / 2
    return m - np.linalg.norm([a - m, x - m, y - m])


def test_replay_and_contrasts():
    assert g.report() == REF
    twins = json.loads(r.OUT.read_bytes())["controls"][1:]
    assert twins[0]["readings"] == twins[1]["readings"]
    assert g.guard(np.array([t["places"] for t in twins])).tolist() == [3, 0]
    for side in "NP":
        row = REF[side]
        assert low(row["guarded_right_even"]) - 4e-8 > (
            0.05754 if side == "N" else 0.01939
        )
        assert low(row["both_extremes"]) - 4e-8 > (0.00358 if side == "N" else 0.00120)
        diff = np.array(row["weak_at_357"]) - row["weak_at_357_after_copy"]
        if side == "N":
            assert low(diff) - 8e-8 > 0.000015
        else:
            assert diff[0] / g.SCALE > 0.000114
            assert diff[1] / g.SCALE < -0.00009


def test_support_no_hidden_right_origin():
    homes, slots = g.m.d.launch.n.chart()
    assert homes[355] == 1557804380
    support = {tuple(i for i in range(446, 456) if i != k) for k in range(446, 456)}
    for t in list(range(1, 8)) * 2:
        for j in np.flatnonzero(slots == t).tolist():
            if j >= 431:
                support |= {
                    tuple(sorted(x + (x == j) - (x == j + 1) for x in s))
                    for s in support
                }
    assert len(support) == 80
    for side in "NP":
        q = np.tile(list(orders(side)), (len(support), 1))
        x = np.repeat(sorted(support), 252, axis=0)
        y, s = g.m.move(x, q, side)
        right = (g.guard(y) == 6) & (s == 1)
        assert right.any()
        assert (y[right, -3:] == [353, 354, 355]).all()
        assert ((q[right, -3:] == 1).sum(axis=1) == 2).all()
        assert not g.guard(x - g.m.STAGE).any()


@pytest.mark.parametrize("side", "NP")
def test_two_named_positives(side):
    homes, slots = g.m.d.launch.n.chart()
    path = homes[351:358]
    weak, e = (5, 1) if side == "N" else (4, -2)
    tr = Sector(
        list(zip(path[:-1], path[1:], strict=True)),
        dict(zip(path, [0, 0, 1, 2, weak, 0, 0], strict=True)),
        [e, e, e + 1, e + 2, 0, 0],
    )
    w = np.array(tr.words)[:, [tr.owners.index(i) for i in path]]
    v = np.zeros((len(w), 3), complex)
    for j in range(3):
        v[:, j] = ((w[:, 2:5] != 0).all(1) & (w[:, j + 2] == weak)) / np.sqrt(2)
    far, tip = g.outward(side)
    hit = (w[:, 0] != 0) & (w[:, -1] != 0)
    for t in range(1, 8):
        a = np.flatnonzero(slots[351:357] == t)
        if slots[350] == t:
            assert not np.any(v[w[:, 0] != 0])
        if slots[357] == t:
            assert not np.any(v[w[:, -1] != 0])
        v = expm(-1j * tr._generator(a)) @ v
        for mask, pred in ((hit, far), (hit & (w[:, -1] == weak), tip)):
            np.testing.assert_allclose(
                v[mask].conj().T @ v[mask],
                pred if t >= 3 else np.zeros((3, 3)),
                rtol=0,
                atol=2e-13,
            )
    assert np.linalg.eigvalsh(far)[0] > (0.06241 if side == "N" else 0.06249)
