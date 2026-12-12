from fractions import Fraction as Q
import json
from math import isqrt
import pytest
from . import read


def test_survey():
    data = read.record()
    assert data == json.loads((read.HERE / "record.json").read_text())
    f, r = data["traces"]
    assert len(f["path"]) == 6
    assert r["path"] == [[b, a, k] for a, b, k in reversed(f["path"])]
    for item in f, r:
        p = item["marker"]
        assert p["returned"] == p["initial"] == ["1", "1/2"]
        assert p["diagonal_returned"] == p["diagonal"] == ["1/2", "1"]
        assert p["opposite_quarter"] == ["1/2", "0"] != p["quarter_turn"]
        assert read.project([2, 1], 1, 0) != p["initial"]


def test_spin():
    # Two 3-4-5 and 5-12-13 speed triangles on one circumference.
    for q in [Q(1), Q(4, 5), Q(3, 5)]:
        p = read.infer((4, Q(5, 4) / q), (Q(36, 5), Q(13, 12) / q))
        assert Q(p["lapse_squared"]) == q * q
        assert Q(p["perimeter_squared"]) == 9
        assert Q(p["lambda_over_12_pi_squared"]) == (1 - q * q) / 9
        # Hold out the 8-15-17 speed triangle.
        assert Q(p["intercept"]) + Q(p["slope"]) / Q(45, 8) ** 2 == (Q(17, 15) / q) ** 2
    with pytest.raises(ValueError):
        read.infer((1, 1), (2, 1))
    with pytest.raises(ValueError):
        read.infer((1, 3), (2, 1))


def test_aliases():
    for v in range(2, 41):
        for u in range(v + 1, 2 * v):
            out = read.next_delay(u, v)
            assert Q(out["prediction"]["lapse_squared"]) <= Q(3, 7)
            y = Q(out["turns_squared"])
            assert isqrt(y.numerator // y.denominator) ** 2 != y
            assert Q(out["prediction"]["slope"]) < u * u
