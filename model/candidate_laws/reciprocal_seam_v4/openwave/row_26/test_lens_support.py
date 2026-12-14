"""Check all supports and the independent proper-volume ranges."""

import json
from math import cos, sin, sqrt

from . import lens_support as m
from .test_lens_ruler import lens_interval
from ...runner import check

F = m.F
DATA = json.loads(m.OUT.read_bytes())


def test_all_supports():
    check(m.read(), DATA)
    a, b, c = m.REGIONS
    for code in range(1, 32):
        sites = {i + 1 for i in range(5) if code >> i & 1}
        assert (sites <= a & c) == (sites <= a & b & c)
    assert F(DATA["missing_fraction_above"]) > F(".0108")


def test_shell_controls():
    # Test worst directional cosines on each strip using geodesic angles.
    for b in [0.05, 0.5, 0.95]:
        for row in m.STRIPS:
            lo, hi, x, y, _ = [v / 1000 for v in row]
            q = sqrt((1 - 0.224**2) * (1 - x * x)) * cos(y) - 0.224 * x
            assert cos(b * 0.46) * cos(b * lo) - q * sin(b * 0.46) * sin(b * lo) < cos(
                b
            )
            assert cos(b * 0.5) * cos(b * hi) - x * sin(b * 0.5) * sin(b * hi) > cos(b)


def test_displaced_centres():
    old = {"12": 0.5, "23": 0.5, "34": 0.5, "45": 0.5}
    for trial in [DATA["free_flat"], *DATA["free_at_full_strength"].values()]:
        new = trial["allocation"]
        for i in range(1, 5):
            for j in range(i + 1, 6):
                cells = set(range(i, j + 1))
                assert abs(m.cost(old, cells) - m.cost(new, cells)) < 1e-12
        assert m.cost(new, {2, 4}) == m.cost(new, {3}) == trial["triple"] > 0
        assert m.cost(old, {2, 4}) == m.cost(old, {3}) == 0


def test_free_ranges():
    rows = json.loads(m.lens.OUT.read_bytes())["full_strength"]
    for name, values in [
        ("reciprocal", (".8134", ".8307", ".7534", ".7563", ".1035", ".1071")),
        ("linear_curvature", (".9056", ".9298", ".7692", ".7739", ".0964", ".1021")),
    ]:
        lo, hi, left, right, minimum, maximum = map(F, values)
        assert lo < float(rows[name][0]["angular_radius"]) - 1e-9
        assert hi > float(rows[name][-1]["angular_radius"]) + 1e-9
        assert lens_interval(lo, left)[0] > F(".5") > lens_interval(hi, right)[1]
        assert minimum < lens_interval(lo, 2 * right)[0]
        assert maximum > lens_interval(hi, 2 * left)[1]
