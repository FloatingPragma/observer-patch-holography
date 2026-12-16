"""Independent sector-blind decoder and projection checks."""

from fractions import Fraction as F
from itertools import combinations
import json
from math import sqrt

import numpy as np
import pytest

from . import spoke_projection as trial


def test_both_orientations_and_error_budget():
    fresh = trial.report()
    saved = json.loads(trial.OUT.read_text())
    raw = json.loads(trial.IN.read_text())
    for label, rev in [("forward", False), ("reverse", True)]:
        data = fresh[label]
        obs = {}
        for i, j in combinations("435X", 2):
            counts = raw["hits_idle_mixed"][j + i if rev else i + j]
            rate, bounds = trial.square(counts, raw["shots"])
            assert max(abs(x - rate) for x in bounds) < (0.0021 if i == "4" else 0.0071)
            obs[i + j] = float(rate)
        d = [obs["4" + j] for j in "35X"]
        x, y, z = map(obs.get, ["35", "3X", "5X"])
        g = (np.add.outer(d, d) - np.array([[0, x, y], [x, 0, z], [y, z, 0]])) / 2
        assert np.linalg.eigvalsh(g)[0] > 0.104
        assert np.std(g.sum(axis=1)) < 0.001
        # Independent Euclidean realization about 4. Remove the normal
        # picked by the three measured arms and compare their centred Gram.
        xyz = np.linalg.cholesky(g)
        n = xyz.sum(axis=0)
        n /= np.linalg.norm(n)
        np.testing.assert_allclose(xyz @ n, data["heights"], atol=1e-12, rtol=0)
        h = xyz @ (np.eye(3) - np.outer(n, n)) @ xyz.T
        a = np.trace(h) / 3
        assert abs(a - data["scale"]) < 1e-12
        assert np.max(abs(h - a * (3 * np.eye(3) - 1) / 2)) < 0.000255
        for key, value in data.items():
            np.testing.assert_allclose(value, saved[label][key], rtol=0, atol=1e-12)
        lo, hi = data["pred_35"]
        assert 2.89 < lo <= obs["35"] <= hi < 2.899
    assert 0.0134 * (1 + (0.0144 / (0.104 - 0.0134)) ** 2) < 0.0138


def test_blind_control_and_unequal_heights():
    raw = json.loads(trial.IN.read_text())
    # Change only X's polarity on X-to-3. Keep 35 out of both decisions.
    hits = raw["hits_idle_mixed"]
    rev = {
        key: trial.square(hits[key[::-1]], raw["shots"])[1]
        for key in ("43", "45", "4X", "3X", "5X")
    }
    trial.train(rev)
    rev["3X"] = trial.square(
        [hits["X3"][0], raw["X3_mixed_half_then_reversed"][2]], raw["shots"]
    )[1]
    with pytest.raises(ValueError, match="incompatible"):
        trial.train(rev)
    a = F(9, 10)
    h = {"3": F(1, 3), "5": F(7, 20), "X": F(3, 10)}

    def point(d):
        return d, d

    boxes = {"4" + i: point(a + v * v) for i, v in h.items()}
    boxes.update({i + "X": point(3 * a + (h[i] - h["X"]) ** 2) for i in "35"})
    interval, pred = trial.train(boxes)
    assert interval[0] <= a <= interval[1]
    assert pred[0] <= 3 * a + (h["3"] - h["5"]) ** 2 <= pred[1]


def test_additive_forecasts_with_independent_colour_standard():
    # Signed counts for the registered consecutive port pairs 1,8,1,0,1.
    xyz = np.cumsum(
        [[0, 0, 0], [0, 1, 0], [0, 0, -1], [0, 1, 0], [-1, 0, 0], [0, 1, 0]], axis=0
    )
    g = np.eye(3) * (1 + 1 / sqrt(5)) - np.ones((3, 3)) / sqrt(5)
    rec = trial.report()
    lo, hi = rec["common_unit_arm_scale"]
    assert 0.9638 < lo < 2 * (1 + 1 / sqrt(5)) / 3 < hi < 0.9660
    for (i, j), (lo, hi) in rec["forecast"].items():
        v = xyz[int(i) - 1] - xyz[int(j) - 1]
        assert lo < v @ g @ v < hi
