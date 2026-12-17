"""What the two independent contacts resolve, and how to break the test."""

from copy import deepcopy

import numpy as np
import pytest

from . import seam_laps as laps
from . import seam_laps_check as audit
from .test_motion import same, saved

RAW = saved("seam_laps_signs")
SURVEY = saved("seam_ruler_signs")["survey"]
REPORT = saved("seam_laps")
READ = REPORT["two_powers"]
SHORT = REPORT["square_only"]


def test_two_contacts_recover_the_four_sites():
    same(laps.make(), REPORT)
    for t in READ["active"]:
        assert t["radius"] < 3.038e-5
        assert abs(t["square"] + 5 / 9) < float(laps.R2)
        assert abs(t["reference"] + 10 / 27) < float(laps.R4)
        assert t["six_volume_lower"] > 0.007327
        assert -0.015641 < t["determinant"][0] < t["determinant"][1] < -0.015613
        assert t["tested"]["comparisons"] == 20
        assert t["tested"]["max_error"] < 9.74e-7
        assert t["mark_change"][0] > 0.001078
        assert t["cuts"][0]["normal_speed_on_matched_programme"][0] == -0.5
    c = READ["consensus"]
    assert c["max_centre"] < 1.081e-6 and c["max_velocity"] < 2.29e-4
    assert REPORT["field_failure_bound"] < 4.38e-25


def test_each_home_alone_and_both_nulls():
    for panel in RAW["panels"]:
        actor = deepcopy(panel)
        actor["cuts"].reverse()
        for q in actor["cuts"]:
            q["reports"].reverse()
            for x in q["reports"]:
                x["bins"].reverse()
        t = laps.identify(actor, RAW["sites"], SURVEY)
        if t["resolved"]:
            target = next(r for r in READ["active"] if r["home"] == t["home"])
            same(t, {k: v for k, v in target.items() if k != "tested"})
        else:
            assert "cuts" not in t
            assert t in READ["control"]
    assert len(READ["control"]) == 2


def test_missing_or_duplicated_settings():
    for failure, label in enumerate(
        ("Settings missing", "Duplicate", "Duplicate arm", "Bad instrument")
    ):
        x = deepcopy(RAW["panels"][-1])
        reports = x["cuts"][0]["reports"]
        if failure == 0:
            reports[0]["bins"].pop()
        elif failure == 1:
            x["cuts"].append(deepcopy(x["cuts"][0]))
        elif failure == 2:
            reports.append(deepcopy(reports[0]))
        else:
            reports[0]["bins"][0][-1] = -1
        with pytest.raises(
            ValueError,
            match={
                "Settings missing": "Missing readings",
                "Duplicate": "Duplicate mark",
                "Duplicate arm": "Orientations",
                "Bad instrument": "Meter",
            }[label],
        ):
            laps.identify(x, RAW["sites"], SURVEY)


def test_reversal_and_failed_unrouting():
    star = saved("seam_star_source")
    for undo, label in ((False, "Changed tag"), (True, "Permutation")):
        x = deepcopy(RAW)
        if undo:
            x["words"][1].pop()
        else:
            x["words"][1].reverse()
        with pytest.raises(ValueError, match=label):
            audit.kick(x, star)


def test_raw_oscillator_replay():
    d = audit.make()
    same(d, saved("seam_laps_check"))
    assert d["bins"] == 1920
    assert d["word_vertices"] == 9
    np.testing.assert_array_equal(d["early"], [0, 0, -2 / 3, 2 / 3])
    assert d["late"] == [0, 0, -1, 1]
    assert d["square_error"] < 4.71e-8 and d["fourth_error"] < 3.19e-5


def test_four_squares_alone():
    for arm in RAW["panels"]:
        panel = deepcopy(arm)
        for cut in panel["cuts"]:
            for cfg in cut["reports"]:
                del cfg["bins"]
        t = laps.identify(panel, RAW["sites"], SURVEY, laps.paired)
        if t["resolved"]:
            assert t["radius"] < 3.751e-7 and abs(t["reference"] - 2 / 3) < laps.PAIR
            assert t["six_volume_lower"] > 0.00733387
            assert "tested" not in t and "square" not in t
            assert t["mark_change"][0] > 0.001138
        else:
            assert t in SHORT["control"]
        panel["cuts"][0]["reports"][0]["pairs"].pop()
        with pytest.raises(ValueError, match="Missing pair"):
            laps.identify(panel, RAW["sites"], SURVEY, laps.paired)
    assert max(t["tested"]["max_error"] for t in SHORT["active"]) < 5.13e-8
    assert SHORT["consensus"]["max_velocity"] < 1.861e-6
    assert SHORT["consensus"]["max_centre"] < 1.265e-8


def test_counts_are_forecasts_and_they_separate_the_mark():
    from . import seam_laps_range as volume

    result = volume.make()
    same(result, saved("seam_laps_range"))
    assert result["unit_weight_loss_bound"] < 1.204e-5
    assert result["wrong_or_missing_bound"] < 1.644e-11
    rows = np.asarray(result["directions_times_sqrt_three"]) / np.sqrt(3)
    assert np.linalg.norm(rows.mean(axis=0)) < 1e-10
    assert (
        np.linalg.svd(rows * min(result["ages"]), compute_uv=False)[-1]
        - 2 * result["radius"]
        > 3.77
    )
    for t in result["teams"]:
        assert t["return_separation"] > 0.001138
        assert t["predictions"][4]["common_sign_extra_variance_unit_response"][0] > 0.86
    # Integrate the radial profile's squared norm and gradient separately.
    u, w = np.polynomial.legendre.leggauss(12)
    r = (u + 1) / 2
    assert np.isclose((w @ (4 * r**4)) / (w @ (r**2 * (1 - r**2) ** 2)), 10.5)
    assert volume.error(10, 100, 100000, 1) > 0.1
    assert volume.misses(0.001, 0.01) > 0.9
    with pytest.raises(ValueError, match="Bandwidth"):
        volume.error(10, 100, 100, 1)
