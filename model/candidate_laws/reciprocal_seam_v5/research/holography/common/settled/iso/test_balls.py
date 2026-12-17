"""Independent metric, sharp branch controls and volume checks."""

import json
from fractions import Fraction as F
from math import pi, sqrt

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.iso import (
    balls as b,
)
from scipy.optimize import brentq


def test_archive():
    d = json.loads((b.HERE / "matched.json").read_text())
    assert d == b.run()
    assert d["native_disjoint_outputs"] == 16 and [
        u["index"] for u in d["records"]
    ] == [2, 4]
    assert d["chart_control"]["noncollinear_each"] == [18, 108, 61, 108]
    for r in d["records"]:
        for chart in r["views"]["first_observer0"]:
            a, c, m, _ = np.array(chart)
            assert np.all(np.cross(a - m, c - m) == 0)


def test_normalization():
    # Product entropy per complete report, compared to conditioning on exterior success.
    gram = b.gram(b.Z, b.UNIFORM, b.Z)
    changed = b.gram(F(3, 10), b.UNIFORM, b.Z)
    assert np.allclose(gram[:2, 2], 0) and np.allclose(changed[:2, 2], 0)
    assert abs(changed[2, 2] - gram[2, 2]) < 1e-12
    ratio = sqrt(np.linalg.det(changed[:2, :2]) / np.linalg.det(gram[:2, :2]))
    assert abs(ratio - 14 / 15) < 1e-12
    assert np.allclose(changed[:2, :2] / 0.7, gram[:2, :2] / 0.75)
    # Loss of the axial report reduces rank at every preparation.
    assert np.linalg.matrix_rank(gram) == 3
    assert np.linalg.matrix_rank(np.diag([1, 1, 0]) @ gram) == 2


def test_direct_sphere_intersection():
    for l in b.L0S:
        v, a = b.integral(b.Z, l)

        def exact(p, v=v):
            radius = brentq(lambda t: b.integral(p, t)[0] - v, 0.15, 1.02, xtol=2e-15)
            return b.integral(p, radius)[1]

        for p in b.MOVES:
            lo, hi = b.exact_match(l, p)
            assert lo <= hi and hi - lo < b.EPS
            assert abs(exact(p) - 4 * pi * float(b.value(p, lo, True))) < 5e-12
        eps = 1e-5
        estimate = (exact(0.25 + eps) - exact(0.25 - eps)) / (2 * eps)
        target = b.shell_derivative(l)
        assert abs(target["dA"] - estimate) < 1e-8
        assert 0 < target["dL"] and -2 * pi < target["dA"] < 0
        assert a > 0 and target["balance_if_binary"] > 1
    for i in range(3):
        assert b.coefficient(i) == [F(1, 3), F(1, 45), F(1, 1575)][i]


def test_discriminator():
    d = json.loads((b.HERE / "matched.json").read_text())
    samples = d["samples"]
    assert all(x <= 1 <= y < 1.00004 for x, y in samples["opposed_ratios"])
    assert [t["d_scalar_half"] for t in samples["control"]] == ["4/9", "0", "-4/9"]
    assert samples["control"][1]["off_centre_ratio"] > 1.0017
