"""Exercise the camera controller on an independent graph and verify its cuts."""

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import edge_camera as c


def fixture():
    """Five active sites, two strict pairs, one colour, a return lane and a clock."""
    edges = [(0, 1), (5, 6), (0, 5), (1, 2), (2, 3), (3, 4), (6, 13),
             (1, 9), (2, 10), (3, 11), (4, 12), (9, 10), (10, 11), (11, 12), (7, 8)]
    charge = {0: -3, 5: -3, 11: 1}
    occupied = {0, 1, 5, 6, 7, 11}
    prior = {1: -3, 6: -3, 11: 1}
    rows = {i: [i, 1, i, [], [], [], [], [], [0]*5+[prior.get(i, 0), charge.get(i, 0)]]
            for i in range(14)}
    for k, (i, j) in enumerate(edges):
        for a, b in ((i, j), (j, i)):
            row = rows[a]
            row[4].append(b)
            row[5].append(len(rows[b][4])-int(a == j))
            row[6].append(int(a in occupied)+4*int(b in occupied) if k >= 2 else (24 if a == i else 18))
            row[7].append(k+5)
            if k < 2:
                row[8][0] = -3 if a == i else 3
    return rows


def run(rows, footprints=None):
    return c.device(rows, tuple(range(5)), (5, 6), (7, 8), footprints)


def test_controlled_windings_leave_the_strict_source_and_inventory_intact():
    marks = {}
    report = run(fixture(), marks)
    assert (report["mobile"], report["parked"]) == (0, 5)
    assert report["negative"] == {"strict_vacancy": 2}
    assert (report["swaps"], report["work36"], report["phase108"]) == (48, 64, 1883)
    assert report["measured12"] == (0, -3, 4, 1, 4)
    assert report["control12"] == (0, -3, 0, 3, 6)
    owners, incident, release, hand = marks[5]
    assert len(owners) == 13 and len(incident) == 15
    assert release == {(0, 1), (1, 2), (2, 3), (3, 4)}
    assert hand == {(7, 8)} and release | hand < incident


def test_missing_storage_and_camera_failures():
    rows = fixture()
    rows[5][8][0] = 0
    with pytest.raises(ValueError, match="storage"):
        run(rows)
    rows = fixture()
    rows[1][8][0] = 0
    with pytest.raises(ValueError, match="Reciprocal"):
        run(rows)
    rows = fixture()
    rows[11][8][5:7] = [0, 0]
    with pytest.raises(ValueError, match="No enrolled route"):
        run(rows)


def test_negative_unwound_control_and_all_integer_prefixes():
    for m in range(1, 17):
        shifts = 2*np.array(c.cuts(m))+3
        np.testing.assert_array_equal(np.r_[0, shifts.cumsum()], c.edge.costs(m))
        witness = np.array([10, 10, 5, 2]+[0]*(4*m-3))
        assert witness@witness == 229
        assert np.dot(witness[:4]**2, [0, -3, 0, 3])+6*sum(np.diff(witness)**2) == -60


def test_untouched_second_link_forces_a_negative_mode_for_any_tail():
    # Row 3 couples to zero at position 4. Every subsequent row vanishes.
    v = np.array([2, 2, 1, 0, 0])
    d = np.diff(np.eye(len(v), dtype=int), axis=0)
    for flux in (-3, -1, 0):
        h = np.diag([0, -3, 2*flux, 999, -111])+6*d.T@d
        np.testing.assert_array_equal(h@v, [0, 0, 2*flux, -6, 0])
    q = c.edge.source.Q
    assert all((q[i]-q[j]) % 3 == 0 for i in (0, 4, 5, 6) for j in (0, 4, 5, 6))
    assert c.cuts(1)[1] % 3 == 2
