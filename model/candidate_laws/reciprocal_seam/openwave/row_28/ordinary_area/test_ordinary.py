"""Check the two-age inversion and its optimal collinearity error."""

from fractions import Fraction as F
import json
from math import isqrt

import pytest

from . import read


def test_oblique_count():
    # Count the admissible j interval at each i independently.
    for radius, expected in ((8, 241), (16, 931)):
        m = isqrt(4 * radius**2 // 3)
        total = 0
        for i in range(-m, m + 1):
            limit = isqrt(4 * radius**2 - 3 * i**2)
            total += (limit - i) // 2 + (limit + i) // 2 + 1
        assert total == expected == read.cells(radius) // 2


def test_sharp():
    receipt = read.record()
    assert receipt == json.loads((read.HERE / "record.json").read_bytes())
    raw = json.loads(read.SOURCE.read_bytes(), parse_float=F)
    for item in receipt["comparisons"]:
        chart = next(d for d in raw["charts"] if d["period"] == item["period"])
        xy = [
            (r["inner"], r["outer"])
            for r in chart["records"]
            if r["profile"] == item["profile"]
        ]
        r = F(item["attaining_ratio"])
        offsets = [y - r * x for x, y in xy]
        e = F(item["sharp_error"])
        assert e > F(1, 10**6)
        assert max(offsets) - min(offsets) == 2 * e * (1 + r)

        # At either printed pair, line slope must be between these extremes.
        def box(i, j, t):
            x, y = xy[i][0] - xy[j][0], xy[i][1] - xy[j][1]
            return (y - 2 * t) / (x + 2 * t), (y + 2 * t) / (x - 2 * t)

        for t in (e, e * F(9999, 10000)):
            bounds = [box(*p, t) for p in item["binding_age_pairs"]]
            assert (max(a for a, b in bounds) <= min(b for a, b in bounds)) == (t == e)


def test_controls():
    a, b = read.control()
    assert a["x"] == b["x"] and a["y"] == b["y"]
    assert F(a["pixel"]) * 2 == F(b["pixel"])
    assert F(a["lambda_in_pi_per_planck_area"]) == 2 * F(
        b["lambda_in_pi_per_planck_area"]
    )
    assert read.curvature(F(4), F(2), F(1)) == 0
    for control in (a, b):
        z = read.curvature(F(16, 9), F(control["x"]), F(control["y"]))
        assert z == F(9, 25)
        assert (
            9 / z
            == 12 / (F(control["pixel"]) * F(control["lambda_in_pi_per_planck_area"]))
            == 25
        )
    points = [(F(10 - i), F(5) - F(i, 2)) for i in (0, 1, 4)]
    assert read.minimum(points)[0] == 0
    with pytest.raises(ValueError):
        read.curvature(1, 2, 1)
