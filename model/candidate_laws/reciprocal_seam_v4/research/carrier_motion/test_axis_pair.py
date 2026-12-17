"""Test the moving-marker calculation without a dynamics inverse."""

import json
from itertools import combinations, product
from pathlib import Path

import numpy as np
import pytest

from . import axis_pair as a


def test_two_solutions_by_distance_completion():
    # Independent distance construction. Complete one 4x4 Gram matrix
    # from a 2x2 principal block by requiring a rank-one Schur complement.
    q = a.report()
    r = a.read("contrast")["optimal"]
    keys = [a.MARK[i] for i in "ABCDE"]
    d = np.zeros((5, 5))
    for i, j in combinations(range(5), 2):
        if (i, j) == (3, 4):
            continue
        pair = [s for s in r if set(map(int, s.split(">"))) == {keys[i], keys[j]}]
        d[i, j] = d[j, i] = r[pair[0]]["measured"] ** 2
    m = (d[0, 1:, None] + d[0, None, 1:] - d[1:, 1:]) / 2
    projection = m[2:, :2] @ np.linalg.solve(m[:2, :2], m[:2, 2:])
    heights = np.sqrt(np.diag(m[2:, 2:] - projection))
    for name, sign in [("same", 1), ("reflected", -1)]:
        g = q[name]
        value = m[2, 2] + m[3, 3] - 2 * (projection[0, 1] + sign * heights.prod())
        assert g["held_square"][0] <= value <= g["held_square"][1]
        pts = np.array([g["position"][x] for x in "ABCDE"]).mean(axis=2)
        d[3, 4] = d[4, 3] = value
        np.testing.assert_allclose(
            ((pts[:, None] - pts) ** 2).sum(axis=-1), d, rtol=0, atol=1e-10
        )
        assert np.sign(pts[4, 2]) == sign
    velocities = np.array(q["same"]["velocity_per_write_colour_lower"])
    assert np.ptp(velocities, axis=-1).max() < 4e-7
    late = velocities[1, 0] + velocities[1, 2] + velocities[0, 2]
    assert np.max(abs(late)) < 4e-7
    assert q["reflected"]["velocity_per_write_colour_lower"][1][0][2][0] > 0.065


def test_signed_corners_and_independent_ranges():
    q = a.report()
    for team in q["receivers"].values():
        z = np.array(team["step_projections"])
        pad = team["pad_in_count_units"] * a.SCALE / 2**21
        choices = z + np.array(list(product([-pad, pad], repeat=12))).reshape(-1, 4, 3)
        for i, coord in enumerate([choices[:, 2], choices.sum(axis=1)]):
            det = np.linalg.det(np.stack((choices[:, 0], choices[:, 1], coord), axis=1))
            lo, hi = team["det_bounds"][i]
            assert lo < det.min() <= det.max() < hi < 0
        normal = np.cross(choices[:, 0], choices[:, 1])
        factors = np.einsum("ij,ij->i", normal, choices.sum(axis=1)) / np.einsum(
            "ij,ij->i", normal, choices[:, 2]
        )
        lower, upper = team["height_ratio"]
        assert 0 < lower < factors.min() < 1 < factors.max() < upper
        assert max(abs(normal).sum(axis=1)) < team["cross_norm_one_upper"]
        r = team["one_bit"]
        assert r["opposite"][1] < r["cut"] < min(r["same"][0], r["lower_step"][0])
        low, high = team["held_square_hoeffding"]
        assert (
            low < q["same"]["held_square"][0] < high < q["reflected"]["held_square"][0]
        )
    assert q["held_contrast_square"][0] <= 1 <= q["held_contrast_square"][1]


def test_blind_relabelling_and_missing_side(monkeypatch):
    report = a.report()
    raw = a.read("turn_records")
    labels = report["reports"]

    # Arbitrary relabelling and reversal of the saved row order.
    def relabel(i):
        return (91 * i + 7) % 997

    raw["arcs"] = [[relabel(x), relabel(y)] for x, y in reversed(raw["arcs"])]
    for t in raw["teams"].values():
        t["outcomes"].reverse()
    monkeypatch.setattr(a, "MARK", {x: relabel(y) for x, y in a.MARK.items()})
    result = a.orientation(raw, "152", labels)[1]
    assert (
        result["det_integer_extrema"]
        == report["receivers"]["152"]["det_integer_extrema"]
    )
    for row in raw["teams"]["152"]["outcomes"]:
        row[1] = row[0]
    with pytest.raises(ValueError, match="unresolved orientation"):
        a.orientation(raw, "152", labels)


def test_receipt_and_clocks():
    expected = json.loads(Path(a.__file__).with_suffix(".json").read_text())
    assert a.report() == expected
    for team in a.read("end_history")["panels"]:
        key = str(team["home"])
        assert expected["appointment_order"][key] == team["ordered_marks"]
        assert [4 * s for s in team["sweeps"]] == expected["writes"]
