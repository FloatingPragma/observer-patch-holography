"""Independent interval, timing and angular comparisons."""

from fractions import Fraction as F
import json

import pytest

from . import contraction_window as w


def test_receipt_and_steps():
    r = w.read()
    assert r == json.loads(w.OUT.read_bytes())
    panel = w.sw.records()
    d = panel["direct_records"]
    for hit, (i, b, j) in zip([True, False], r["C_B_C"], strict=True):
        assert (b - i >= d[0][4]) == hit
        assert (j - b >= d[4][0]) == hit
        assert b <= panel["productive_ticks"][4] and j <= panel["productive_ticks"][0]
    assert r["scale_ratio_above"] == "1976/1977"
    assert F(r["comoving_volume_ratio_above"]) == F(1976, 1977) ** 3
    # Extra late minus early lengths after a unit upward step at t.
    assert (
        min(13952 - max(t, 6498) - max(7456 - t, 0) for t in range(4000, 10001)) == 3952
    )
    with pytest.raises(ValueError):
        w.floor(r["C_B_C"], 2, 7000)


def test_ramps_and_all_six_arms():
    p = w.sw.records()
    yes, no = w.read()["ramps"]
    for r in (yes, no):
        assert F(r["late"]) == 7454 + F(7905, 2) * F(r["inverse_scale_rise"])
    assert F(yes["late"]) < 7456 < F(no["late"])
    assert not no["star_distances"]
    # Exact one-way thresholds at the earliest long and latest short spans.
    for h, d in zip(p["direct_records"][0][1:], yes["star_distances"], strict=True):
        high = min(3952, 2 * h - 2)
        assert 2 * h - 2 + F(2 * high + int(high == 3952), 4000) < 2 * F(d) < 2 * h


def test_local_bearing_inputs():
    r = w.read()["flat_exact_order"]
    assert F(r["increment_upper"]) == 1 + F(2, 7454)
    assert F(r["increment_lower"]) == F(2935, 2937) * F(3728, 3727) > F(995, 1000)
    # Direct bounds on the two home bearings in the reversed clock window.
    a, b = F(r["increment_lower"]), F(r["increment_upper"])
    d = 3728
    r2, s2 = [
        2 * b * span * (F(1, d) + 2 / (a * (t - 1)))
        for span, t in [(3, 2939), (111, 2938)]
    ]
    assert r2 < F(762, 10000) ** 2
    assert s2 / 2 < F(1073, 10000) and s2 * (1 - s2 / 4) < F(4506, 10000) ** 2
    assert b * b / (2937 * a - 2 * b) < F(1, 1000)
    assert F(r["incompatible_angular_upper"]) < F(993, 1000) < a
