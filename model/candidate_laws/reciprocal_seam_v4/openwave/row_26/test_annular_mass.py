"""Independently check the outer degeneracy and the signed inversion."""

from fractions import Fraction as Q
import json
from math import asin, sqrt

from . import annular_mass as a


def test_replay_and_blind_inference():
    d = a.run()
    assert json.loads(a.OUT.read_bytes()) == d
    left, right = d["reference"], d["matched_outer"]
    assert left["ball_outer"] == right["ball_outer"]
    for row in (left, right):
        for shell, label, keys in [
            (False, "ball_interval", ["ball_outer", "ball_inner"]),
            (True, "annulus_interval", ["annulus"]),
        ]:
            lo, hi = a.inverse({key: row[key] for key in keys}, shell)
            assert row[label] == [lo, hi]
            assert lo < row["h"] < hi
            assert 0.00897 < lo / a.UNIT < hi / a.UNIT < 0.01003
            assert left[label][0] > right[label][1]


def test_exact_outer_degeneracy():
    # Linear term and global derivative bound for u<=h/s.
    def total(h, s):
        leading = h * (3 - Q(9, 20) * s * s)
        return leading, leading / (1 - Q(3, 2) * h / s)

    lo, hi = total(Q(1, 100), 1)
    assert total(Q(9, 1000), 1)[1] < lo < hi < total(Q(9, 1000), Q(1, 2))[0]


def test_bracket_and_inner_boundary():
    for h in (Q(1, 200), Q(1, 100), Q(1, 20)):
        j = a.excess(float(h))
        lo, hi = a.bracket(h)
        assert 9 * h / 4 < lo < j < hi
        # Flat comparator has a different inner boundary at aR.
        for radius in (0.9, 1, 1.1):
            outer = (radius**3 + 7 + j) ** (1 / 3)
            gain = outer**2 + radius**2 - 5
            corrected = (5 + gain - radius**2) ** 1.5 - radius**3 - 7
            assert abs(corrected - j) < 1e-13
            if h < Q(1, 20):
                lo, hi = a.inverse(
                    {"annulus": round(a.UNIT * gain)}, True, Q(str(radius))
                )
                assert lo < h * a.UNIT < hi
            if radius != 1:
                assert abs((4 + gain) ** 1.5 - 8 - j) > 0.5
        # Uniform source core, analytic interior integral as a calibration.
        u = float(h)
        exact = 1.5 * (asin(sqrt(u)) - sqrt(u * (1 - u))) / u**1.5 - 1
        assert abs(a.core(u, 1) - exact) < 1e-12
