"""Exact interval tests and planted comparisons for the 108-setting export."""

from itertools import combinations_with_replacement, product
import json

from . import lepton_spacing as l


def test_counts_and_resolved_bands():
    manifest, crossings, bands = l.inputs()
    assert manifest.startswith("da2481fb55") and crossings == 36
    assert sorted(x.count for x in bands) == [1, 1, 18, 18, 18, 18]
    assert bands[-1].hi / bands[0].lo < l.Q("14.237") < l.MU - 5 * l.U_MU
    assert l.TARGET[0] > l.Q(".05917") and l.TARGET[1] < l.Q(".05922")
    assert l.result() == json.loads(l.OUT.read_text())


def test_corners_and_repeated_bands():
    _, _, bands = l.inputs()
    for x, y, z in combinations_with_replacement(bands, 3):
        if x == z:
            continue
        lo, hi = l.span(x, y, z)
        corners = [
            (b - a) / (c - a)
            for a, b, c in product(*[(s.lo, s.hi) for s in (x, y, z)])
            if a <= b <= c
        ]
        assert min(corners) == lo and max(corners) == hi
        assert l.distance((lo, hi)) > l.Q(".01538")


def test_all_calibrations_and_missing_middle():
    tests = l.result()["tests"]
    assert tests["pooled"]["tested"] == 50
    assert all(not s["compatible"] for s in tests.values())
    assert tests["reverse"]["closest"]["distance"] > 0.023
    best = tests["pooled"]["closest"]
    assert best["order"] == ["pair_1", "split_six_1", "split_two_3"]
    assert (
        153.14
        < best["predicted_mu_over_e"][0]
        < best["predicted_mu_over_e"][1]
        < 153.27
    )
    _, _, bands = l.inputs()
    a, b = bands[0].lo, bands[-1].hi
    middle = a + (l.MU - 1) * (b - a) / (l.TAU - 1)
    assert l.scan([*bands, l.Band("control", middle, middle)])["compatible"] == 1
    assert not l.scan(
        [*bands, l.Band("moved", middle * l.Q("1.01"), middle * l.Q("1.01"))]
    )["compatible"]
