"""Receipt replay and the optical implications on the measured comparisons."""

from fractions import Fraction as F
from math import factorial, pi
import json

import numpy as np
import pytest

from ....unison_relay.echo.test_echo import compare
from . import budget, chart, read, acquire


@pytest.fixture(scope="module")
def data():
    raw = read.report()
    compare(json.loads(json.dumps(raw)), json.loads(read.OUT.read_text()))
    return raw


def test_point_records_trigger_proper_turn_obstruction(data):
    trial = data["point"]
    assert trial["writes"] == 759
    assert trial["degrees"]["76"] > trial["degrees"]["80"]
    counts = {}
    for r in trial["rows"]:
        assert not any(r["change"].values())
        for target, trace in r["local"].items():
            e = r["e"] if r["e"] != 61 else int(target)
            expected = {
                76: 2,
                80: 3,
                72: 2,
                66: 2,
                119: 2,
                74: 3,
                73: 3,
                2: 1,
                62: 1,
                63: 1,
            }[e]
            assert trace["raw"] == expected
            assert trace["first"][:2] == [expected] * 2
            counts[e] = 1 + counts.get(e, 0)
    assert len(counts) == 10 and set(counts.values()) == {8}


def test_full_aperture_and_confounders(data):
    trial = data["aperture"]
    assert trial["writes"] == 4840
    assert [s["local12"]["right"] for s in trial["summary"]] == [144, 144, 106]
    expected = dict(
        zip(acquire.PANEL, [1, 2, 2, 3, 3, 3, 4, 4, 5, 5, 5, 6], strict=True)
    )
    for row in trial["rows"]:
        assert row["local"]["first"][0] == row["local"]["raw"] == expected[row["e"]]
        for k in ("gain", "sign", "order", "words"):
            assert (row["change"][k] or 999) > 6
    assert sum(r["change"]["different_stop"] for r in trial["rows"]) == 24
    assert sum(bool(r["change"]["sign"]) for r in trial["rows"]) == 25
    s = trial["summary"][0]
    assert s["vertex"]["right"] == 6022 and s["seam"]["right"] == 16594
    assert s["shifted"]["right"] < s["faster"]["right"] < s["vertex"]["right"]


def test_match_counts_and_thresholds_at_fine_level(data):
    for row in data["fine"]["rows"]:
        t = {179: 6, 41: 7}[row["e"]]
        assert row["local"]["raw"] == row["contact"]["raw"] == t
        assert row["local"]["first"][1] == t
        assert row["local"]["first"][0] >= 7
    assert data["fine"]["summary"][0]["local12"]["right"] == 0


def test_delayed_only_on_matched_trials(data):
    d = budget.compare(data)
    saved = json.loads(budget.OUTPUT.read_text())
    assert d["comparisons"] == saved["comparisons"]
    clean = [
        (r["seed"], r["edge"])
        for r in d["comparisons"]
        if r["vertex"] == 12 and r["usable"][0]
    ]
    assert clean == [(202612904, 69), (202612906, 77), (202612907, 64), (202612907, 68)]
    assert all(
        r["usable"][0] == r["usable"][1] and not r["usable"][2]
        for r in d["comparisons"]
    )
    assert not any(r["prepared"] for r in data["later"]["rows"] if r["w"] == 1)
    assert sum(r["12"]["isolated"] for r in data["later"]["rows"] if r["w"] == 2) == 2
    m = d["models"]
    assert 0.97356 < m["minimum_rho_limit"] < 0.97357 and m["mean_G00_limit"] > 1.1026
    assert m["clock_bound"] > 2.088
    assert 1 < m["flat_earlier_travel"] < 2
    assert max(m["last_short_flight"].values()) < 1
    for k in m:
        if isinstance(m[k], dict):
            for key in m[k]:
                np.testing.assert_allclose(m[k][key], saved["models"][k][key])
        else:
            np.testing.assert_allclose(m[k], saved["models"][k])


def test_held_out_early_close():
    rows = budget.pulses()
    assert rows == json.loads(budget.OUTPUT.read_text())["fresh"]
    assert len(rows) == 8
    for r in rows:
        assert r["graph"] == 2 and r["round"] == 3
        assert r["first"] == [2] * 3 and r["raw"] == 2
        assert (r["changes"]["gain"] or 999) > 2


def test_angle_enclosures():
    # Exact bounds via nested positive roots. b=(sqrt(5)+1)/4, s=b-1/2,
    # c^2 = (1+sqrt((1+1/sqrt(5))/2))/2.
    lo, hi = F("2.23606797"), F("2.23606798")
    assert lo**2 < 5 < hi**2
    b, s, c = F(".8090169"), F(".3090169"), F(".9619385")
    assert b < (lo + 1) / 4 < (hi + 1) / 4 < F(".8090171")
    assert s == b - F(1, 2)
    assert (2 * c * c - 1) ** 2 > (1 + 1 / lo) / 2
    r = F(".9735")
    for a, x, y in [(b, F(".61621"), F(".9065")), (s, F(".95367"), F(".3055"))]:
        assert x * x < 1 - (r * (a + F(".0000002"))) ** 2
        upper = sum(
            (-1) ** j * y ** (2 * j + 1) / factorial(2 * j + 1) for j in range(5)
        )
        assert upper < r * a
    assert b * F(".95367") + s * F(".61621") > c
    assert (s / c) ** 2 > F(".103")

    # For k(theta,1)=2x(x+sqrt(1+x^2)), bracket the square roots.
    def k(x, z):
        return 2 * x * (x + z)

    for a, z in [(s, F("1.04665")), (b, F("1.28627"))]:
        assert z * z < 1 + a * a
    assert F("1.38757") ** 2 > 1 + c * c
    assert k(s, F("1.04665")) > F(".837")
    assert 4 * k(b, F("1.28627")) > 3 * k(c, F("1.38757"))


def test_calibration_is_not_a_clock_measurement():
    assert budget.interval(0.97) < 0 < budget.interval(chart.RHO)
    assert budget.C > budget.B + budget.S and budget.C < pi
