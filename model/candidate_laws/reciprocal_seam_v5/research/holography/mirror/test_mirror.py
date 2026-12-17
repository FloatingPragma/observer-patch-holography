"""Replay the two frozen predictions without rewriting their input files."""

import os
from pathlib import Path

import pytest
import sympy as sy

from . import check, decoder, draw, phase, registration, transfer, verify
from . import instrument as ins


def test_sites_and_bases():
    sites = check.load("sites")
    assert sites["level202"] == registration.level202()
    assert [r["centres"] for r in sites["complete"]] == [15, 54, 231, 1016]
    assert sy.Matrix([ins.preparation(k) for k in ins.LAUNCHES]).det() == -sy.Rational(
        1, 2
    )
    assert phase.all_primary()[-1] == "-1/128"
    for j in (0, 1):
        assert sy.Matrix(ins.arm(j).tolist()).det() == -sy.Rational(1, 8)


@pytest.mark.skipif(
    "OPH_V5_OBSERVATIONS" not in os.environ, reason="requires small spheres"
)
def test_complete_spheres():
    assert registration.register(Path(os.environ["OPH_V5_OBSERVATIONS"])) == check.load(
        "sites"
    )


def test_predictions_and_controls():
    a, b = check.evaluate(), verify.verify()
    assert a["held"] == check.load("result")["held"]
    assert b["outcome"] == check.load("primary_result")["outcome"]
    for i, n in zip((a["held"], b["outcome"]), (164, 178), strict=True):
        assert i["arm_single_and_joint"] + i["late"] == 924
        assert i["max_fraction"] < 1 and i["swapped_failures"] == n
    assert a["intermediate_record_misses"] == 2709
    assert [p["excess"] for p in a["two_launches"]] == ["1/8", "63/4096"]
    assert b["absolute_angle_bound_about_pi_over_two"] == 0.01
    assert abs(b["relative_phase_estimate"] - 1.57076605748) < 1e-10
    assert len(a["separate_interventions"]) == 8


@pytest.mark.parametrize("prefix", ["", "primary_"])
def test_calibration_and_tamper(prefix):
    data, held = [check.load(prefix + k) for k in ("train", "held")]
    pred = decoder.fit(data)
    assert check.against_counts(data, held, pred)["joint_only"] == 528
    pred["predictions"][0][2] += 1
    with pytest.raises(AssertionError):
        check.against_counts(data, held, pred)


def test_draw_links():
    assert draw.pins() == check.load("freeze")
    assert phase.signature() == check.load("primary_freeze")
    assert draw.PLAN == draw.digest(draw.ROOT / "PLAN.md")
    assert 2 * check.load("result")["bins"] + 4 == 8936


@pytest.mark.skipif(
    "OPH_TRACK_RECORDS" not in os.environ,
    reason="requires world-mode seven-site counts",
)
def test_transfer():
    a = transfer.evaluate(os.environ["OPH_TRACK_RECORDS"])
    assert a["files"] == check.load("transfer")["files"]
    assert a["misses"] == 0 and a["comparisons"] == 14336
    assert a["max_error"] < 0.00023
    assert a["passive_misses"] == 9114 and a["pair_comparisons"] == 10752
