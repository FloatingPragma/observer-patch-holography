"""Independent material, field and no-click controls for the camera protocol."""

import numpy as np
import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import frame_camera as c
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import frame_sharp


def ladder():
    """A trivalent test fixture with a strict pair, one colour and spare vacancies."""
    edges = [*c.op.EDGES, (0, 10)]
    edges += list(zip((10, 0, *range(2, 10)), range(11, 21), strict=True))
    edges += [(i, i+1) for i in range(11, 20)]+[(11, 21), (20, 22)]
    q = {0: 0, 1: -3, 14: 1}
    start = {0: -3, 14: 1}
    rows = {i: [i, 0, i, [], [], [], [], [], [0]*5+[start.get(i, 0), q.get(i, 0)]]
            for i in range(23)}
    for k, (i, j) in enumerate(edges):
        for a, b in ((i, j), (j, i)):
            row = rows[a]
            row[4].append(b)
            row[5].append(len(rows[b][4])-int(a == j))
            row[6].append(int(a in q)+4*int(b in q) if k else (18 if a == 0 else 24))
            row[7].append(k+1)
            if k == 0:
                row[8][0] = 3 if a == 0 else -3
    return rows


def test_all_bookings_from_measured_material_and_nonzero_flux():
    rows, sites = ladder(), tuple(range(11))
    out = c.verify(rows, sites)
    assert (out["start36"], out["final36"], out["phase108"]) == (9, 308, 51526)
    assert (out["swaps"], out["work36"], out["control_work36"]) == (287, 299, 0)
    assert out["field36"] == [-9, -30, -27, -30, -27, -30, -27, -30, -9, -45]
    rows[1][8][0] = 0
    with pytest.raises(ValueError, match="reciprocal"):
        c.prepare(rows, sites)


def test_wrong_camera_fails_before_interpretation(monkeypatch):
    monkeypatch.setattr(c.Path, "read_bytes", lambda self: b"{}")
    with pytest.raises(ValueError, match="camera"):
        c.camera(c.Path("."), "row9")


def test_normalize_only_uniform_checkout_endings(tmp_path):
    p = tmp_path/"camera"
    for data in (b"a\nb\n", b"a\r\nb\r\n"):
        p.write_bytes(data)
        assert c.camera_bytes(p) == b"a\nb\n"
    for data in (b"a\rb\n", b"a\r\nb\n"):
        p.write_bytes(data)
        assert c.camera_bytes(p) == data


def test_hand_needs_a_disjoint_upper_and_vacancy():
    rows = {0: [0, 0, 0, [], [1], [0], [1], [19], [0]*8],
            1: [1, 0, 1, [], [0], [0], [4], [19], [0]*8]}
    assert c.hand(rows, (0, 1), set()) == (0, 1)
    with pytest.raises(ValueError, match="neutral"):
        c.hand(rows, (0, 1), {1})
    rows[0][8][6] = 1
    with pytest.raises(ValueError, match="neutral"):
        c.hand(rows, (0, 1), set())


@pytest.mark.parametrize("colour", [1, 2, 3])
@pytest.mark.parametrize("shift", [-5, 2])
def test_one_turn_preserves_individual_colours(colour, shift):
    w = {0: 0, 1: 6, 2: 2, 3: 0, 4: colour}
    f = {(0, 1): -1, (1, 2): 2, (2, 3): -3, (0, 3): 1, (1, 4): 0}
    initial = w.copy()
    c.loop(lambda i, j: c.op.arms.book(w, f, i, j), (0, 1, 2, 3), (0, 1, 4), shift)
    assert w == initial
    assert f == {(0, 1): -1-shift, (1, 2): 2-shift, (2, 3): -3-shift,
                 (0, 3): 1+shift, (1, 4): 0}


def test_exit_rank_before_and_after_circulation_and_alignment():
    unit = sp.eye(10)
    exchange = sum(((unit[:, i]-unit[:, j])*(unit[i, :]-unit[j, :])
                    for i, j in c.op.EDGES), sp.zeros(10))
    for delta, rank in (([-9, 0, 9, 18, 27, 36, 45, 72, 93, 9], 10),
                        ([-9, 0, 9, 18, 21, 18, 27, 30, 27, 9], 10),
                        (c.op.field(0), 9)):
        h = sp.diag(*delta)+18*exchange
        assert sp.Matrix.vstack(*[(h**j)[9, :] for j in range(10)]).rank() == rank
        assert c.confined(delta) == (rank == 9)
    assert c.op.integer_bound(1) == 10**18
    assert c.op.integer_bound(2) == 10**12
    np.testing.assert_allclose([frame_sharp.setting(0, i)[1] for i in (0, 1)], [.2, 0], atol=2e-12, rtol=0)
