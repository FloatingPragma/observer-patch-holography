"""Check both protocols independently of the sector generator exponentiation."""

import json
from itertools import combinations
from math import atan2, log, pi, sqrt

import numpy as np

from .. import blind_gate
from . import beat


def test_exact_exchange():
    placements = tuple(combinations(range(4), 2))
    eye = np.eye(6)
    occ = np.array([[int(i in w) for i in range(4)] for w in placements])
    turns = []
    for a in range(3):
        swap = {a: a + 1, a + 1: a}
        perm = [
            placements.index(tuple(sorted(swap.get(x, x) for x in t)))
            for t in placements
        ]
        turns.append(((1 - 1j) * eye + (1 + 1j) * eye[:, perm]) / 2)
    u = eye
    for a in beat.ld.MOVE:
        u = turns[a] @ u
    x = occ[:, 0] - occ[:, 1]
    y = occ[:, 2] - occ[:, 3]
    two = np.column_stack([x, y])
    t = beat.path.QUARTER
    assert np.array_equal(u @ two, two @ t)
    assert np.array_equal(turns[0] @ turns[2] @ two, -1j * two)
    for i in range(2):
        first, second = [placements.index((i, j)) for j in (2, 3)]
        for power, sign in ((1, 1), (3, -1)):
            a = np.linalg.matrix_power(turns[1], power) @ (
                eye[first] + 1j * eye[second]
            )
            z = a[first].conjugate() * a[second]
            assert z == sign * (i - 0.5) + 0.5j


def test_rotated_pilots():
    group = blind_gate.axes()[0]
    v = beat.panel.design()[0]
    lifted = {
        tuple(np.array(r).reshape(3, 3) @ x) for r in group for x in beat.panel.REPS
    }
    assert lifted == set(map(tuple, 16 * v))
    assert all(round(np.linalg.det(np.array(r).reshape(3, 3))) == 1 for r in group)


def test_drives_and_held_counts():
    data = beat.run()
    beat.experiment.replay(data, json.loads((beat.HERE / "beat.json").read_text()))
    phase = data["beat"]
    assert abs(phase["matched"]["angle"][0]) < phase["matched"]["angle"][1] < 0.001
    assert abs(phase["extra_DB"]["angle"][0] - pi / 2) < 0.001
    assert phase["erased"]["angle"] is None
    assert abs(data["one_turn"]["angle"][0] - pi / 2) < 0.0005
    u = np.array([0.6, 0.8, 0])
    for tag in ("pole", "near", "far", "node"):
        row = data[tag]
        y = np.array(row["y"])
        q = (1 / 6 - (u @ y) ** 2) / 28
        p = 0.5 + q / 36
        for item, raw, prob in zip(row["read"], row["raw"], (p, 1 - p), strict=True):
            assert sum(raw["pair"]) == beat.N
            assert all(
                sum(z) == beat.N
                for r in ("forward", "inverse", "unrotated")
                for z in raw[r]
            )
            gap = log(2 * (1 - prob) / prob)
            for key in ("gap", "contact_gap"):
                l, _, h = item[key]
                assert l < gap < h
            lo, _, hi = item["beat_prediction"]
            assert lo < 128 * pi * (gap / log(2) - 1) < hi
            assert (lo < 0 < hi) == (tag == "node")
            for name, sgn in (("forward", 1), ("inverse", -1), ("unrotated", 0)):
                theta = atan2(0.5, sgn * (prob / (2 - prob) - 0.5))
                a, e = item[name]["angle"]
                assert abs(a - theta) < e
        x = row["joint"]
        cross = -np.cross(y, u) * (u @ y) / (49 * 9) / (1 - (q / 18) ** 2)
        assert np.linalg.norm(x["cross"] - cross) < x["cross_error"]
        assert (np.linalg.norm(x["cross"]) > x["cross_error"]) == (
            tag in ("node", "far")
        )
        s = sqrt(1 - y @ y)
        assert row["pilot"]["lapse"][0] <= s <= row["pilot"]["lapse"][2]
        lo, _, hi = row["blinded_log_ratio"]
        assert lo < row["target_log_ratio"] < hi
    assert data["near"]["blinded_log_ratio"][2] < data["far"]["blinded_log_ratio"][0]
    assert data["far"]["joint"]["minimum_axis_rotation"] > 0.012
    assert data["node"]["joint"]["minimum_axis_rotation"] > 0.012
    assert data["near"]["joint"]["log_gap_ratio"][2] < data["near_extrapolated"][0]
