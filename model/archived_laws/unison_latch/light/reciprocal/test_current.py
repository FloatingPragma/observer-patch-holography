"""Re-read the declared archives and challenge the inference without new draws."""

import json
from math import log, sqrt

import numpy as np
import pytest

from . import current, fresh, regional, transport


def test_gain_read_against_load_words():
    data = current.report()
    saved = json.loads(current.OUT.read_text())
    assert data["receipts"] == saved["receipts"]
    assert data["tolerance"] == saved["tolerance"] == 1e-7
    for label, n, m in (
        ("fresh", 8880, 1019),
        ("seats", 11520, 1336),
        ("reservoir", 31320, 3699),
    ):
        cases = data["cases"][label]
        assert sum(c["contacts"] for c in cases.values()) == n
        assert sum(c["active"] for c in cases.values()) == m
        for key, c in cases.items():
            assert c["zero_misses"] == c["active"]
            assert c["max_error"] < 1e-9
            assert c["nearest_alternative"] > 5e-5
            for k, v in c.items():
                assert v == pytest.approx(saved["cases"][label][key][k], abs=1e-9)


def test_ambiguous_and_corrupted_readings():
    _, (info, t, _) = next(fresh.load())
    mesh = current.layout(info)
    lo, hi, c = (t[k][:1].copy() for k in ("lo", "hi", "close"))
    bad = c.copy()
    bad[0, 61] += 10
    with pytest.raises(ValueError, match="missing"):
        current.recover(mesh, lo, hi, bad)
    with pytest.raises(ValueError, match="ambiguous"):
        current.recover(mesh, lo, hi, c, tol=10)
    with pytest.raises(ValueError, match="tied"):
        current.recover(mesh, lo, lo, c)
    # A later seam can have coincident alternative closes in exact arithmetic.
    x = 1 / (sqrt(6) - 1)
    p = current.hypotheses(*(np.array([z]) for z in (2, 2 + x, sqrt(1 - x * x), 0)))
    assert p[0, 1] == pytest.approx(p[0, 2])


def test_holdout():
    data = transport.report()
    saved = json.loads(transport.OUT.read_text())
    assert data["receipt"] == saved["receipt"]
    rows = data["cases"]
    assert [len(c["fixed"]) for c in rows.values()] == [3, 4, 3, 2, 4, 4]
    for key, c in rows.items():
        assert c["complete"] and c["fixed"][-1] == 80
        assert c["largest_close_error"] < 1e-9
        for k, v in c.items():
            if isinstance(v, float):
                assert v == pytest.approx(saved["cases"][key][k], abs=1e-9)
            else:
                assert v == saved["cases"][key][k]
        for step in c["ledger"]:
            assert step["live"] + step["recorded"] == c["opening_discrepancies"]
    assert [
        sum(c[k] for c in rows.values())
        for k in ("later_contacts", "later_loop_n", "later_12_n", "later_12_inside")
    ] == [6480, 9072, 216, 204]
    assert [
        sum(s[k] for c in rows.values() for s in c["ledger"])
        for k in ("strict", "vacancy_moves", "double_moves", "quiet_extremes")
    ] == [57, 639, 323, 80]


def test_inversion_stops_before_scoring_data():
    _, (i, t, _) = next(fresh.load())
    mesh = current.layout(i)
    fixed, opening = transport.identify(
        mesh, *(t[k][:3] for k in ("lo", "hi", "close", "lab"))
    )
    assert fixed == [14, 79, 80]
    c = t["close"].copy()
    c[3:] = np.nan
    visits = t["lab"].copy()
    visits[3:] = -1
    f, a = transport.identify(mesh, t["lo"], t["hi"], c, visits)
    assert f == fixed
    np.testing.assert_array_equal(a, opening)


def test_regional():
    data = regional.report()
    saved = json.loads(regional.OUT.read_text())
    assert data["receipt"] == saved["receipt"]
    for key, region in data["regions"].items():
        original = saved["regions"][key]
        for name in (
            "homes",
            "score_sums",
            "words_and_orientations",
            "before_hand",
            "recorded",
        ):
            assert region[name] == original[name]
        for name, d in region["calibrated"].items():
            assert d == pytest.approx(original["calibrated"][name])
        assert region["recorded"]["slopes"]["9_to_21"] == pytest.approx(-0.75 * log(3))
        assert region["before_hand"]["slopes"]["5_to_21"] == pytest.approx(-log(3))
        assert region["calibrated"]["slopes"]["9_to_21"] < -0.83
    small, inner, outer = data["regions"].values()
    assert small["homes"] == [8, 11]
    assert inner["homes"] == [4, 8, 11, 12] and outer["homes"] == [0, 4, 8, 11, 12, 16]
    assert inner["score_sums"] == {
        "9": [0, 0, 0, 8],
        "5": [0, 0, 2, 2],
        **{str(k): [0, 0, 2, 8] for k in (21, 33, 69)},
    }
    assert outer["score_sums"]["5"] == [0, 0, 0, 2, 2, 0]
    assert outer["score_sums"]["9"] == [0, 0, 0, 0, 8, 0]
    x, y = [r["calibrated"]["slopes"] for r in (inner, outer)]
    assert abs(x["9_to_5"] - y["9_to_5"]) < 1e-12
    assert x["5_to_21"] < 0 < y["5_to_21"]
    for label, (a, b) in data["weights"].items():
        assert a == pytest.approx(saved["weights"][label][0])
        assert b == pytest.approx(saved["weights"][label][1])
        dv = b["at12"] - a["at12"]
        assert 0 < b["at11"] - a["at11"] <= dv
        assert a["contrast"] - b["contrast"] >= dv / 2


def test_clock_elimination():
    from . import separate

    data = separate.report()
    saved = json.loads(separate.OUT.read_text())
    for k in ("receipt", "scale", "tolerance", "entropy"):
        assert data[k] == saved[k]
    assert len(data["comparisons"]) == 4
    for label, result in data["comparisons"].items():
        assert result == saved["comparisons"][label]
        assert min(result["normal"]) > 0.34
        assert min(result["source_projections"].values()) > 0.00065
        assert result["targets"]["calibrated"]["min_max_error"] > 0.32
        assert result["targets"]["recorded"]["min_max_error"] > 0.51


def test_clock_elimination_can_fail():
    from . import separate

    clock = {
        "9_to_5": {
            "clock_before_read": [0, 1],
            "clock_after_reset": [0, 1],
            "reset_delta": [0, 0],
        },
        "5_to_21": {
            "clock_before_read": [0, 0],
            "clock_after_reset": [0, 0],
            "reset_delta": [0, 0],
        },
    }
    with pytest.raises(ValueError, match="unstable"):
        separate.separate(clock, {})


def test_two_home_sufficiency():
    from . import sufficient

    report = sufficient.report()
    saved = json.loads(sufficient.OUT.read_text())
    assert report["receipt"] == saved["receipt"]
    assert report["held_orientations"] == 32
    assert report["held_regional_panels"] == 16
    assert report["words_and_orientations"] == 12
    assert report["with_one_bit"] == 24
    assert report["min_margin"] > 0.00176
    assert report["max_error"] < 1e-12
    assert report["max_unresolved"] == pytest.approx(saved["max_unresolved"], abs=1e-12)
    assert report["max_unresolved"]["corrected_field"] > 0.00047
    for key, row in report["calibration"].items():
        assert row == pytest.approx(saved["calibration"][key])
        assert sufficient.decode(report["calibration"], key, row[0]) == 0
        assert sufficient.decode(report["calibration"], key, row[1]) == 1
    with pytest.raises(ValueError, match="ambiguous"):
        sufficient.decode({"00": [-1.0, 1.0]}, "00", 0.0)
