"""Independent controls on triangle bounds and the area instrument."""

from fractions import Fraction as Q
import json
import math

import pytest

from . import offset, trace


def test_uniform_and_reversed():
    unit = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    assert trace.triangle(unit, Q(0)) == (1, Q(1))
    assert trace.triangle(unit[::-1], Q(0)) == (-1, Q(1))
    assert trace.triangle(unit, Q(1, 3)) == (0, Q(0))
    assert trace.triangle([unit[0], unit[1], unit[0]], Q(0)) == (0, Q(0))


def test_exact_bounds_and_sensitivity():
    source = json.loads((trace.HERE / "record.json").read_text())
    saved = json.loads((trace.HERE / "trace.json").read_text())
    assert trace.comparison(source) == saved
    floors = [r["lower_ppb"] for r in saved["bounds"]]
    assert min(floors) == floors[11] == 8860
    assert max(floors) == floors[8] == 9810938
    # Cross-check the zero-error bound with the absolute spherical angle.
    for w in trace.comparison(source, Q(0))["bounds"]:
        for ids in w["triangles"]:
            a, b, c = rows = [
                tuple(map(Q, source["sums"][w["t"]][str(i)])) for i in ids
            ]

            def dot(x, y):
                return sum(i * j for i, j in zip(x, y, strict=True))

            x, y, z = [math.sqrt(dot(v, v)) for v in rows]
            area = 2 * math.atan2(
                abs(trace.det(a, b, c)),
                x * y * z + z * dot(a, b) + y * dot(a, c) + x * dot(b, c),
            )
            assert Q(w["lower_fraction"]) < area / (3 * math.pi)
    source["sums"][0]["3"] = ["0", "0", "0"]
    with pytest.raises(AssertionError):
        trace.comparison(source)


def test_area_background():
    saved = json.loads((trace.HERE / "offset.json").read_text())
    assert offset.record() == saved
    original = json.loads(
        (trace.HERE.parent / "operational_endpoint" / "record.json").read_text()
    )
    control, changed = original["level2"]
    assert {p["difference_sha256"] for p in saved["survey"]} == {control["record_hash"]}
    assert control["first"] == changed["first"]
    assert (control["area"], changed["area"]) == ("160", "317/2")
    assert [p["background_first"] for p in saved["survey"]] == ["-12/5", "0", "12/5"]
