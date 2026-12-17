"""Test the ordered release, angular and source comparisons, and independent route."""

import json
from fractions import Fraction as F
from math import log
from pathlib import Path

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skysource import (
    boosted as b,
)


def test_ordered_dark_and_singlet():
    for f in b.filters.survey(True):
        miss, lines, _ = b.ordered(f)
        full = np.eye(4)
        b.close(miss.sum(axis=0) + lines.sum(axis=0), full)
        for k in (1, 2):
            b.close(lines[k], float(f.gain**2) / 2 * b.paired.SINGLET)
        v = np.array([1.0, 0.0, 0.0])
        for s in (1, -1):
            fail, read, _ = b.observe(f, 1.0, v, s * v)
            b.close(fail[:3], [0, 0.5, 0.25])
            b.close(read[1:3], float(f.gain**2) * (1 - s) / 32)
        b.close(b.blank_probe(f), float(b.reciprocal(f)))
        b.close(b.observe(f, 0.0, v, -v)[1], 0.0)


def test_ternary_outcomes_from_pilot():
    # Check a fresh oblique signal with changed opportunities.
    u = np.array([-0.25, 0.375, 0.125])
    q = 9 / 16
    for f in b.filters.survey(True):
        gain = float(f.gain**2 / 16)
        for i, e in enumerate(np.eye(3)):
            b.close(b.answer(f, q, u, e) / gain, q * np.array([1 + u[i], 1 - u[i]]) / 2)
        p = b.receiver(f, q, u)
        b.close(p[0], 1 - gain)
        counts = b.tangent.counts(F(9, 16), F(-1, 4), F(3, 8), F(1, 8))
        b.close(p[1:] / gain, np.array(counts[1], float))
        b.close(b.contrast(f, q, u)["one_order_k_over_gain"], -float(counts[2]))


def test_contrasts_are_different_readers():
    settings = list(b.filters.survey(True))
    for i, whole in ((0, -9 / 8), (-1, -48 / 49)):
        y = b.contrast(settings[i], b.Q, b.CENTER)
        b.close(y["one_order_k_over_gain"], -9 / 32)
        b.close(y["two_orders_k_over_gain"], -9 / 16)
        b.close(y["all_levels_k_over_gain"], whole)
        d = b.differences(settings[i])
        b.close(d["tangents"]["q"]["accepted_order_secant_k"], 0)
        b.close(d["tangents"]["q"]["entropy_nats_per_gain"], -9 / 16 * log(2))
        assert d["raw_unthinned_blank_dS_plus_dC_per_q"] < -3
    for f in (settings[1], settings[-1]):
        y = b.survey(f, b.Q, b.CENTER)
        assert y["transverse_area_ratio_with_failures"] > 5
    assert (
        b.survey(settings[-1], b.Q, b.CENTER)["transverse_area_ratio_with_failures"]
        > 64
    )


def test_preparation_and_all_records():
    file = Path(b.__file__).with_suffix(".json")
    r = json.loads(file.read_text())
    assert r["registration"]["manifest"] == b.paired.entrance()["manifest"]
    assert r["preparation"] == b.preparation()
    assert b.delivery()["sharp_pairs"] == 21
    assert r["frequency_checks"] == 2720
    rng = np.random.default_rng(b.SEED)
    for key in ("slow", "OPH"):
        for a in r[key]:
            mu = F(a["gain"])
            if key == "slow":
                assert a["frames_visible_at_reference"]
                assert mu * F(a["equalize_fraction"]) == F(49, 262144)
            for trial in a["trials"].values():
                draws, _ = b.sample(rng, np.array(trial["probability"]))
                assert draws.tolist() == trial["count"]
            draws, _ = b.sample(rng, np.array(a["R_probabilities"]))
            assert draws.tolist() == a["R_counts"]
            c = a["calibrated_by_Y_return"]
            assert abs(c["ratio"] + 9 / 32) < c["simultaneous_bound_under_model"] < 0.09
            if key == "slow":
                assert c["simultaneous_bound_under_model"] < 0.049


def test_angular_gain_for_off_axis_reference():
    u = np.array([0.125, -0.25, 0.375])
    for f in b.filters.survey(True):
        y = b.survey(f, 3 / 8, u)
        prediction = (
            3 / 8 * float(f.gain**2) / 4 * np.linalg.inv(np.eye(3) - np.outer(u, u))
        )
        b.close(y["coarse_metric"], prediction)


def test_six_tilt_tensor_witness():
    words = list(b.filters.survey(True))
    r = b.parity_witness(words)
    z = r["odd_difference_residuals"]
    b.close(z["one_order_k_over_gain"], 0)
    b.close(z["parallel_pass_over_gain"], 0)
    b.close(z["all_levels_k_over_gain"], 12 / 49)
    assert r["full_residual_per_p_at_matched_volume"] < -0.28
    # Verify the entire signed price via the populations of the two
    # opposite input words, independently of the sign meter.
    for v in [np.array([0.0, 0.0, 0.75]), np.array([-0.125, 0.25, -0.5])]:
        for f in words:
            ratios = b.contrast(f, 0.625, v)
            a = np.diag(f.target @ b.paired.prep(v) @ f.target).real
            delta = np.diag(
                f.target @ (b.paired.prep(v) - b.paired.prep(-v)) @ f.target
            ).real
            b.close(
                ratios["all_levels_k_over_gain"],
                4 * 0.625 * (a @ delta[::-1]) / float(f.gain) ** 2,
            )
