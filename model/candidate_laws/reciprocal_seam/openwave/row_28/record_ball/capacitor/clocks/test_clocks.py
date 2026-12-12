"""Check the actual charged cut prices against the two proposed field clocks."""

from fractions import Fraction as F
import json
from pathlib import Path

from .check import check, INNER, OUTER, label

HERE = Path(__file__).resolve().parent


def test_counterexample():
    check()


def test_echo_ratio():
    _, _, a, b = label(INNER)
    _, _, c, d = label(OUTER)
    lo, hi = a / d, b / c
    assert F(91569275680, 10**11) < lo < hi < F(91569275681, 10**11)
    for limit, near in ((32, F(11, 12)), (256, F(76, 83)), (1024, F(706, 771))):
        assert lo.limit_denominator(limit) == hi.limit_denominator(limit) == near
        assert not lo <= near <= hi


def test_echo_count():
    charged = json.loads((HERE.parent / "cuts/record.json").read_bytes())
    layers = json.loads((HERE.parent / "layers/record.json").read_bytes())
    assert charged["manifest_sha256"] == layers["manifests"][charged["run"]]
    assert all(z["charged"]["work"] == "1/12" for z in charged["cases"])
    x, y, _, _ = label(INNER)
    v, w, c, d = label(OUTER)
    gamma = 1 / (2 * F("137.036"))
    lower = gamma * c * (1 / y - 1 / v)
    upper = gamma * d * (1 / x - 1 / w)
    assert F("0.0225983") < 72 * lower < 72 * upper < F("0.0225984")
    # One round trip of n free field steps gives s_b=n/6.
    # An elementary charge moves three thirds, W_1=1/(4m).
    min_slope, max_slope = 1 / (24 * upper), 1 / (24 * lower)
    assert F("132.753") < min_slope < max_slope < F("132.754")
    assert max(z["transferred"] for z in layers["cuts"]) == 138 < 2 * min_slope
