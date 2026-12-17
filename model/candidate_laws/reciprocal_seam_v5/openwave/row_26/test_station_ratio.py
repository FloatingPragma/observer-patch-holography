"""Audit the spatial gradient, the held ratio and a nuisance rescaling."""

import json
from copy import deepcopy
from math import isclose

from . import station_bound as bounds
from . import station_ratio as m


def test_gradient():
    saved = json.loads(m.PROJECTION.read_bytes())
    for rec in saved["records"].values():
        for pair, interval in zip(((4, 8), (14, 18)), rec["intervals"], strict=True):
            assert list(m.gradient(rec, *pair)) == interval["limits"]
    assert saved["step"] == 1 / 16
    assert saved["registration"]["registered_means"][0][0] == "centre"
    assert saved["registration"]["registered_means"][1][0] == "plus"
    if m.SOURCE.exists() and m.sha256(m.SOURCE.read_bytes()).hexdigest() == m.PIN:
        assert m.extract() == saved


def test_annular_bound_against_records():
    station = json.loads(m.PROJECTION.read_bytes())
    report = json.loads(m.bank.OUT.read_bytes())
    for mode, profile in station["records"].items():
        for i, idx in enumerate((12, 14, 18)):
            p = profile["sites"][str(idx)]
            assert abs(bounds.H[mode][i] - p["corrected_H"]) < 1e-12
            assert p["error_H"] <= bounds.ERROR[i]
        for j, trial in enumerate(report["stations"][:2]):
            for i, route in enumerate(trial["calibration"]["routes"]):
                x, y, z = route["band"]
                assert max(y - x, z - y) + 1 / m.bank.DEN <= bounds.CAL[j][i]
            for design in ("clock", "offset"):
                blanks = tuple(b["public"][2] for b in trial[mode][design]["banks"])
                assert blanks == bounds.BLANK[mode][design][j]
    bounds.test_order()
    bounds.test_hidden_redistribution()


def test_cancellation():
    d = json.loads(m.PROJECTION.read_bytes())
    varied = deepcopy(d)
    for record in varied["records"].values():
        for reading in record["sites"].values():
            reading["corrected_H"] = 7 * reading["corrected_H"] + 2
            reading["error_H"] *= 7
    for a, b in zip(
        m.spatial(d)["interval"], m.spatial(varied)["interval"], strict=True
    ):
        assert isclose(a, b, abs_tol=1e-14, rel_tol=0)


def test_offset():
    saved = json.loads(m.OUT.read_bytes())
    assert m.run() == saved
    assert saved["joint_failure_bound"] < 3.4e-8
    low, high = saved["spatial"]["interval"]
    alternatives = saved["spatial"]["designs"]
    for s in ("bits", "active"):
        lo, hi = saved["reports"]["clock"][s]["interval"]
        for v in ("primary", "count", "reverse"):
            for x in alternatives[v]:
                assert max(low, lo) < x < min(high, hi)
        assert hi < min(alternatives["constant_clock"])
        assert max(alternatives["reflect"]) < lo
        assert saved["reports"]["offset"][s]["interval"][1] + 0.005 < low
