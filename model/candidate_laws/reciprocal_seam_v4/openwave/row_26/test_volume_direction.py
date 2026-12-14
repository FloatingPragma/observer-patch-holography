"""Exact independent corner and held-coordinate checks."""

from fractions import Fraction as F
from itertools import product
import json

from . import volume_direction as v


def test_affine_coordinate_and_counterexample():
    out = v.read()
    assert out == json.loads(v.OUT.read_bytes())
    _, rows = v.inputs()
    for k, scale in [(1, 2), (7, -3), (100, F(1, 10))]:
        rate = {name: scale * (w - k * m) for name, (m, w) in rows.items()}
        assert rate["Y"]
        for key, panel in out["held"].items():
            c, d = map(F, panel["nominal"])
            assert rate[key] == c * rate["B"] + d * rate["Y"]
        # Add one independent optical volume variation to the A trial.
        # B and Y are unchanged, the predicted interval now fails.
        c, d = [list(map(F, bounds)) for bounds in out["held"]["A"]["outer"]]
        interval = [a * rate["B"] + b * rate["Y"] for a, b in product(c, d)]
        assert not min(interval) <= rate["A"] + 1 <= max(interval)


def test_endpoints_and_all_input_corners():
    out = v.read()
    _, r = v.inputs()
    # Signs of departures W-kM at k=1 and of their slopes control all k>=1.
    lo, hi = map(F, out["Z_over_X_bounds"])
    assert F("6.70") < lo < hi < F("9.50")
    for pairs in product(*(v.corners(r[key]) for key in "UHAB")):
        for weights in [(-1, 1), (-1, 0)]:
            u, h, a, b = [
                sum(y * z for y, z in zip(weights, pair, strict=True)) for pair in pairs
            ]
            x = h - F(3, 20) * u
            z = a - F(129, 200) * b
            fixed = a - F(5, 8) * b
            assert x > 0 and fixed > 0 and lo * x <= z <= hi * x
            if weights[1]:
                assert x / (r["Y"][1] + v.H) >= F(out["X_over_Y_above"]) > 1
                assert (
                    fixed / (r["Y"][1] + v.H)
                    >= F(out["fixed_over_Y_above"])
                    > F("13.97")
                )
