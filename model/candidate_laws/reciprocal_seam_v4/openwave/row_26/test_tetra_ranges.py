"""Range-only curvature, permutation checks, vacuum and anisotropic controls."""

from itertools import permutations
import json
import numpy as np
import pytest
from . import tetra_ranges as t


def test_tetrahedral_contraction():
    # Independent sectional contributions and cross terms in 3D.
    m = np.array([[3, 2, 1], [2, 4, -3], [1, -3, -4.0]])
    for radius in (0.02, 0.04):
        x = radius * np.vstack([np.zeros(3), t.U])
        areas = np.cross(x[None, :, :], x[:, None, :])
        r = np.einsum("ija,ab,ijb->ij", areas, m, areas)
        d = t.chords(x) - r / 3
        v = t.infer(d, radius)
        assert v["raw"] * 27 / 8 / radius**4 == pytest.approx(2 * np.trace(m), abs=1e-9)
        for order in permutations(range(1, 5)):
            ind = [0, *order]
            p = t.infer(d[np.ix_(ind, ind)], radius)
            assert p["scalar"] == pytest.approx(v["scalar"], abs=2e-9)
            np.testing.assert_allclose(sum(p["weights"]), 4)
        flat = t.synthetic(radius, "space", 0)
        assert flat["raw"] * 27 / 8 / radius**4 == pytest.approx(4.875)
        assert abs(flat["scalar"]) < 2e-10


def test_two_radii_and_independent_nonzero_curvatures():
    data = json.loads(t.OUT.read_bytes())
    y = t.report()
    for q, ref in zip(y["controls"], data["controls"], strict=True):
        assert q["combined"] == pytest.approx(ref["combined"], abs=2e-8)
        assert abs(q["combined"] - q["scalar"]) < 0.003
        if q["section"]:
            assert (
                abs(q["combined"] - q["scalar"])
                < abs(q["inner"]["scalar"] - q["scalar"]) / 30
            )
    for q in y["ranges"]:
        for s in q["surveys"]:
            assert abs(s["scalar"]) < 2e-6
            if q["preparation"] == "equal_gain":
                assert s["self_max"] < 4e-12


def test_distance_tolerance_for_regular_control():
    for r in (0.02, 0.04):
        d = t.chords(np.vstack([np.zeros(3), r * t.U]))
        for eps in (3.4e-5, 1e-8):
            # All vertices of the ten-dimensional input error box.
            tri = np.triu_indices(5, k=1)
            for i in range(1024):
                offset = np.zeros_like(d)
                offset[tri] = eps * (2 * ((i >> np.arange(10)) & 1) - 1)
                actual = t.infer(d + offset + offset.T, r)["scalar"]
                assert abs(actual) < t.tolerance(r, eps)
