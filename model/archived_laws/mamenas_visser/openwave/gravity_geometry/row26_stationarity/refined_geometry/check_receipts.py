"""Independent totals, convex hull and finite spectral check from stored receipts."""

from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

directory = Path(__file__).resolve().parent
shell = json.loads((directory / "shell-receipts.json").read_bytes())
material = json.loads((directory / "first-variation.json").read_bytes())
for name, panel in shell["panels"].items():
    cert = panel["exact_certificate"]
    points = np.array(cert["center_numerators"]) / cert["grid"]
    hull = ConvexHull(points)
    assert len(hull.simplices) == 20 and len(hull.vertices) == 12
    for key, value in (("area", hull.area), ("volume", hull.volume)):
        assert abs(panel["closed_shell"][key] - value) < 1e-10
    for row in panel["timed_edges"].values():
        assert row["total_ticks"] / (2 * row["returns"]) == row["mean"]
    for part in ["exact_certificate", "count_certificate"]:
        c = panel[part]
        radius = Fraction(c["radius"])
        y = Fraction(c["fixed_point_displacement_bound"])
        k = Fraction(c["contraction_bound"])
        assert (
            0 < k < 1
            and y + k * radius < radius
            and c["all_face_support_margin_lower"] > 0
        )
    if name != "resident_free":
        # Original seam is the path crossing midpoint of the opposite unfolded diagonal.
        midpoint = (points[5] + points[7]) / 2
        routed = np.linalg.norm(points[0] - midpoint) + np.linalg.norm(
            points[1] - midpoint
        )
        assert abs(routed - 1) < 1e-10 and np.linalg.norm(points[0] - points[1]) < 1
        assert (
            panel["count_certificate"]["skew_interval"][0]
            > panel["max_skew_for_a_common_angular_center_inside"]
        )
for name, panel in material["panels"].items():
    counts = np.array(panel["ab_feedback_word_by_six_terminal"])
    assert counts.shape == (16, 6) and counts.sum() == 2**29
    p = counts.sum(axis=0) / counts.sum()
    assert abs(-p @ np.log(p) - panel["complete_spectral_entropy"]) < 1e-12
    if name.startswith("matched"):
        s = Fraction(panel["first_sector"])
        b = Fraction(panel["triplet_admixture"])
        alpha = Fraction(3, 4) - s / 2
        overlap = alpha * (Fraction(1, 3) - (1 - b) / 10)
        assert overlap == Fraction(31, 192)
        assert all(abs(v - 192 / 161) < 1e-12 for v in panel["lengths"].values())
reference = np.array([10, 1, 1, 30, 3, 3]) / 48
score = -np.log(reference)
table = material["ordinary_modular_score"]
for offset, panel in table["held_arms"].items():
    t = Fraction(offset)
    S = Fraction(1, 4) + t
    K = Fraction(3, 4) - S / 2
    b = 1 - 10 * (Fraction(1, 3) - Fraction(31, 192) / K)
    p = np.array(
        [float(w * x) for w in (S, 1 - S) for x in (1 - 2 * b / 3, b / 3, b / 3)]
    )
    np.testing.assert_allclose(
        p @ score + p @ np.log(p), panel["relative_entropy"], rtol=0, atol=1e-14
    )
assert abs(table["exact_tangent"] - (math.log(3) + (62 / 45) * math.log(10))) < 1e-13
print(
    "Independent convex hulls, native seam reconstruction, clock counts, six bins and modular deficits verified."
)
