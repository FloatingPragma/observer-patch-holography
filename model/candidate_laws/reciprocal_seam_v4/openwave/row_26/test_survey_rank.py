"""Test the curvature contracts against independent pair-movement equations."""

from itertools import combinations
import json
import numpy as np
from flint import fmpq_mat

from . import survey_rank as sr


def constraints(name):
    x = np.stack([sr.points()[i][1] for i in name])
    rows = []
    for i, j in combinations(range(len(x)), 2):
        m = np.zeros_like(x)
        m[i] = x[i] - x[j]
        m[j] = -m[i]
        v = np.cross(x[i], x[j])
        rows.append(m.ravel().tolist() + [int(v[a] * v[b]) for a, b in sr.PARTS])
    return fmpq_mat(rows)


def test_invisible_diagonal():
    name = "123456X"
    m = constraints(name)
    # Motion cancels a unit change in D=K'_22 on every measured pair.
    t = [0] * 12 + [-1, 0, 1] * 2 + [1, 0, 1]
    assert m * fmpq_mat([t + [0, 0, 0, -1, 0, 0]]).transpose() == fmpq_mat(21, 1)
    assert m.rank() == 19
    assert m.transpose().nrows() == 27
    assert sr.system(name)[3].nullspace() == [sr.sp.eye(6)[:, i] for i in (1, 3)]


def test_raw_slopes():
    for name in ["123456Y", "123456Z", "12356XY", "12456WZ", "12345XY"]:
        raw = constraints(name)
        assert raw.rank() == 21
        _, d, e = sr.exact(name)
        for row, target in [(d, sr.DIAG), (e, sr.OFF)]:
            w = fmpq_mat([[str(v) for v in row]])
            assert w * raw == fmpq_mat([[0] * 21 + list(map(int, target))])
    assert sr.system("123456Y")[3].tolist() == [
        [-2, 0, 0, 0, 0, 0],
        [-2, 0, 1, 0, 0, 0],
        [2, 1, 1, 0, 0, 0],
        [-2, 0, 2, 0, 0, -2],
        [2, 1, 2, 0, 1, 2],
        [-2, -2, -2, -2, -2, -2],
    ]
    assert set(sr.panel("12345XY")["weights"]) & {s + "Y" for s in "123456X"} == {
        "1Y",
        "2Y",
        "3Y",
        "5Y",
        "XY",
    }


def test_exact_search():
    data = sr.report()
    saved = json.loads(sr.OUT.read_text())
    for name, panel in data["panels"].items():
        if "gain" in panel:
            assert abs(panel.pop("gain") - saved["panels"][name].pop("gain")) < 1e-12
    assert data == saved
    assert data["layouts"]["6"]["shortest"] == []
    assert data["layouts"]["7"]["shortest"] == ["12356XY", "12456WZ"]
    assert len(data["extend_X_by_Y"]) == 9
    assert all(v.startswith("12") and len(v) == 5 for v in data["extend_X_by_Y"])
    assert "1235X" in data["extend_X_by_Y"]
    for s in data["layouts"].values():
        assert sum(s["counts"].values()) in (120, 210)
