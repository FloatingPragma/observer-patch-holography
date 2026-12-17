"""Verify the registered release, sign ambiguity and need for two comparisons."""

import json

import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam_v5.research.holography.entropy.response import (
    meter,
)


@pytest.fixture(scope="module")
def receipt():
    return meter.result()


def test_provenance_and_replay(receipt):
    assert json.loads(json.dumps(receipt)) == json.loads(
        (meter.HERE / "receipt.json").read_text()
    )
    assert receipt["archive"]["j_YZ"] == -3
    assert receipt["archive"]["labels"][3] == 6
    assert receipt["contrasts"][0]["hold"]["release_BXYZ"][3] == 0


def test_both_fair_outcomes_and_unselected_weight():
    for seed in (0, -3):
        state = meter.primary(seed)
        total = 0
        for lower in [False, True]:
            for moved, lost in [(False, False), (True, False), (True, True)]:
                arm, p = meter.condition(state, seed, lower, moved, lost)
                total += p
                assert len(arm) == 2
                assert sum(abs(a) ** 2 for a in arm.values()) == pytest.approx(1)
        assert total == 1


def test_same_early_late_sign_failure(receipt):
    pos, neg, quiet = receipt["contrasts"]
    assert pos["exchanged"]["work"] == "1/2" and neg["exchanged"]["work"] == "-1/2"
    assert quiet["exchanged"]["work"] == "0"
    for k in ["hold", "exchanged"]:
        assert pos[k]["B_colour_probability"][:2] == neg[k]["B_colour_probability"][:2]
    assert neg["dP_B"][-1] > pos["dP_B"][-1] > 0
    assert quiet["dP_B"] == [0, 0, 0]
    for item in [pos, neg, quiet]:
        assert item["B_change_without_X_selection"][0] < -0.249


def test_two_stops_and_each_omission(receipt):
    a, b = [c["dP_B"] for c in receipt["contrasts"][:2]]
    m = np.array([a[1:], b[1:]]).T
    assert np.linalg.det(m) < -2e-8
    for x in (np.array([0.03, -0.02]), np.array([0.05, 0.05])):
        u, v = m @ x
        d, p, q = m[0, 0], m[1, 0], m[1, 1]
        work = (2 * d * v - (p + q) * u) / (2 * d * (p - q))
        assert work == pytest.approx((x[0] - x[1]) / 2, abs=1e-14)
    for row in m:
        z = np.array([row[1], -row[0]])
        assert abs(z @ row) < 1e-15
        assert abs(z[0] - z[1]) > 1e-7


def test_common_signed_mean_and_auxiliary_geometry(receipt):
    a, b = receipt["contrasts"][:2]
    mean = sum(meter.F(q["exchanged"]["work"]) for q in [a, b]) / 2
    assert mean == 0 and (a["dP_B"][2] + b["dP_B"][2]) / 2 > 0.033
    # Curvature sensitivity on the auxiliary static metric, at fixed volume.
    from model.candidate_laws.reciprocal_seam_v5.research.holography.entropy.area.seat import (
        static,
    )

    k = 0.0003
    s = static(k)
    area_fixed_volume = s["area_ratio"] - 1
    h = np.sqrt(k)
    volume_fixed_radius = 3 * (0.5 - np.sin(2 * h) / (4 * h)) / k - 1
    area_fixed_radius = (np.sin(h) / h) ** 2 - 1
    assert area_fixed_volume == pytest.approx(volume_fixed_radius, abs=4e-9)
    assert area_fixed_radius == pytest.approx(
        5 * volume_fixed_radius / 3 + 4 * k * k / 315, abs=1e-11
    )
