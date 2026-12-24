"""Tests for the matched-observable dark-sector diagnostic.

Covers the estimator-correctness control (both channels must recover a known
constant on synthetic matched data with paired ratio one) and mutation
guards for the wrong subtraction sign, a missing or moved deep cut, and
wrong mass-to-light values, plus receipt replay and the independent
verifier.
"""

from __future__ import annotations

import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import verify_matched_observable_independent as replay  # noqa: E402
import exterior_profile  # noqa: E402
import matched_observable_diagnostic as mod  # noqa: E402
import rar_deep_regime_diagnostic as base  # noqa: E402

A0_TRUE = 1.0e-10
MASSES_MSUN = (1.0e9, 3.0e9, 1.0e10)


@pytest.fixture(scope="module")
def result() -> dict:
    return mod.run()


def synthetic_tables(
    masses_msun=MASSES_MSUN, a0: float = A0_TRUE, r_max_kpc: float = 60.0
) -> tuple[list[dict], list[dict]]:
    """Exact point-mass realizations of the deep laws with zero scatter.

    v_bar^2 = G M / r is encoded through the disk component at the committed
    mass-to-light value, and v_obs^2 = v_bar^2 + sqrt(G M a0) exactly, so
    both channels must recover a0 and their paired ratio must be one.
    """
    t1, t2 = [], []
    for k, m_sun in enumerate(masses_msun):
        name = f"SYN{k:02d}"
        mass = m_sun * base.M_SUN
        t1.append(
            {
                "name": name,
                "quality": 1,
                "inclination_deg": 60.0,
                "e_inclination_deg": 2.0,
                "L36_gsun": (mass / base.M_SUN) / base.UPSILON_DISK / 1e9,
                "MHI_gsun": 0.0,
                "vflat_kms": 0.0,
                "e_vflat_kms": 0.0,
            }
        )
        v_a2 = math.sqrt(base.G_SI * mass * a0)
        for r_kpc in np.geomspace(0.5, r_max_kpc, 25):
            r_m = float(r_kpc) * base.KPC_M
            vbar2 = base.G_SI * mass / r_m
            vobs = math.sqrt(vbar2 + v_a2)
            t2.append(
                {
                    "name": name,
                    "rad_kpc": float(r_kpc),
                    "vobs_kms": vobs / base.KM,
                    "e_vobs_kms": 0.05 * vobs / base.KM,
                    "vgas_kms": 0.0,
                    "vdisk_kms": math.sqrt(2.0 * vbar2) / base.KM,
                    "vbul_kms": 0.0,
                }
            )
    return t1, t2


def test_committed_receipt_matches_code(result: dict) -> None:
    stored = mod.RECEIPT_PATH.read_bytes()
    assert hashlib.sha256(stored).hexdigest() == replay.RECEIPT_SHA256
    receipt = json.loads(stored)
    assert replay.first_difference(receipt, json.loads(json.dumps(result))) is None
    assert receipt["schema"] == mod.SCHEMA
    assert receipt["physical_claim"] is False
    assert receipt["source_derived_output"] is False
    assert receipt["seen_data_postdiction"] is True


def test_channel_a_reuses_committed_corrected_fit(result: dict) -> None:
    committed = json.loads(
        (HERE / "receipts" / "sparc_deep_regime_diagnostic.json").read_text(
            encoding="utf-8"
        )
    )
    primary = result["primary_fraction_0p1"]["channel_a_rar"]
    assert primary["a0_m_s2"] == pytest.approx(
        committed["deep_radial_acceleration"]["a0_fixed_exponent_m_s2"], rel=replay.FIT_RTOL, abs=0
    )
    assert primary["n_points"] == committed["deep_radial_acceleration"]["n_points"]
    sweep_0p3 = committed["deep_radial_acceleration_fraction_sweep"][0]
    assert sweep_0p3["deep_fraction_of_reference_a0"] == 0.3
    assert result["sensitivity_fraction_0p3"]["channel_a_rar"]["a0_m_s2"] == pytest.approx(
        sweep_0p3["a0_fixed_exponent_m_s2"], rel=replay.FIT_RTOL, abs=0
    )


def test_fit_roundoff_keeps_discrete_results_and_tiny_scales():
    fit = 8.750402247718735e-11
    reference = {"a0_m_s2": fit, "count": 175, "verdict": True}
    compare = replay.first_difference
    assert compare(reference, dict(reference, a0_m_s2=8.750402247734519e-11)) is None
    assert compare({"reference_a0_m_s2": fit}, {"reference_a0_m_s2": fit * (1 + 1e-12)}) is not None
    for value in (0.0, fit * 1.000001, math.inf, math.nan):
        assert compare(reference, dict(reference, a0_m_s2=value)).startswith("$.a0_m_s2")
    for change in (dict(count=176), dict(count=175.0), dict(verdict=1), dict(a0_m_s2=[]), dict(extra=0)):
        assert compare(reference, dict(reference, **change)) is not None


def test_anomalous_subtraction_sign_and_mass_to_light() -> None:
    # Hand value: 1e10 - (30e3^2 + 0.5*40e3^2 + 0.7*10e3^2) = 8.23e9 m^2/s^2.
    # A flipped subtraction sign, an added baryonic term, or any other
    # mass-to-light value changes this number.
    v_a2, vbar2 = mod.anomalous_squared_speed_m2s2(100.0, 30.0, 40.0, 10.0)
    assert vbar2 == pytest.approx(1.77e9, rel=1e-12)
    assert v_a2 == pytest.approx(8.23e9, rel=1e-12)
    # Signed gas convention: a negative gas component subtracts.
    v_a2_neg, vbar2_neg = mod.anomalous_squared_speed_m2s2(100.0, -30.0, 40.0, 10.0)
    assert vbar2_neg == pytest.approx(-3.0e7, rel=1e-12)
    assert v_a2_neg == pytest.approx(1.003e10, rel=1e-12)


def test_deep_cut_fixed_absolute_and_shared(result: dict) -> None:
    primary = result["primary_fraction_0p1"]
    assert primary["deep_cut_g_bar_max_m_s2"] == 0.1 * 1.2e-10
    assert primary["channel_b_matched"][
        "deep_outermost_requirement_g_bar_max_m_s2"
    ] == primary["deep_cut_g_bar_max_m_s2"]
    sens = result["sensitivity_fraction_0p3"]
    assert sens["deep_cut_g_bar_max_m_s2"] == 0.3 * 1.2e-10
    assert result["deep_cut"]["reference_a0_m_s2"] == 1.2e-10
    # The cut is live on the committed snapshot: it excludes galaxies.
    assert primary["channel_b_matched"]["n_outermost_not_deep"] > 0
    assert (
        primary["channel_b_matched"]["n_used"]
        < primary["channel_b_matched"]["n_candidate_galaxies"]
    )


def test_synthetic_both_channels_recover_true_a0() -> None:
    t1, t2 = synthetic_tables()
    fraction = 0.3
    b_res = mod.channel_b(t1, t2, fraction)
    summary = b_res["summary"]
    assert summary["n_used"] == len(MASSES_MSUN)
    assert summary["n_outermost_not_deep"] == 0
    assert summary["a0_unweighted_log_mean_m_s2"] == pytest.approx(A0_TRUE, rel=1e-9)
    assert summary["a0_same_radius_mass_variant_m_s2"] == pytest.approx(
        A0_TRUE, rel=1e-9
    )
    acc = base.accelerations(t1, t2)
    block = mod.fraction_block(t1, t2, acc, fraction)
    assert block["channel_a_rar"]["a0_m_s2"] == pytest.approx(A0_TRUE, rel=1e-6)
    paired = block["paired_common_set"]
    assert paired["n_common_galaxies"] == len(MASSES_MSUN)
    assert abs(paired["point_log10_ratio_b_over_a"]) < 1e-6
    lo, hi = paired["log10_ratio_95pct"]
    assert abs(lo) < 1e-6 and abs(hi) < 1e-6


def test_unsubtracted_proxy_is_biased_upward() -> None:
    # The audited proxy defect: the finite-radius total speed without
    # baryonic subtraction overestimates a0 in every synthetic galaxy.
    t1, t2 = synthetic_tables()
    rows = mod.outermost_retained_points(t1, t2)
    meta = {r["name"]: r for r in t1}
    for name, r in rows.items():
        vo = r["vobs_kms"] * base.KM
        mass = (
            base.UPSILON_DISK * meta[name]["L36_gsun"] * 1e9
            + base.GAS_HELIUM * meta[name]["MHI_gsun"] * 1e9
        ) * base.M_SUN
        proxy = (vo * vo) ** 2 / (base.G_SI * mass)
        matched = r["v_a2"] * r["v_a2"] / (base.G_SI * mass)
        assert proxy > matched
        assert matched == pytest.approx(A0_TRUE, rel=1e-9)
        assert proxy > A0_TRUE


def test_missing_deep_cut_is_detected() -> None:
    # A galaxy whose outermost point is not deep must be excluded at the
    # committed cut and admitted only when the cut is moved, so deleting or
    # loosening the cut changes counted sample sizes.
    t1, t2 = synthetic_tables()
    t1_extra, t2_extra = synthetic_tables(
        masses_msun=(1.0e10,), r_max_kpc=3.0
    )
    t1_extra[0]["name"] = "SHALLOW"
    for row in t2_extra:
        row["name"] = "SHALLOW"
    b_res = mod.channel_b(t1 + t1_extra, t2 + t2_extra, 0.3)
    assert b_res["summary"]["n_outermost_not_deep"] == 1
    assert b_res["summary"]["n_used"] == len(MASSES_MSUN)
    assert "SHALLOW" not in b_res["names"].tolist()
    loose = mod.channel_b(t1 + t1_extra, t2 + t2_extra, 5.0)
    assert loose["summary"]["n_used"] == len(MASSES_MSUN) + 1
    assert "SHALLOW" in loose["names"].tolist()


def test_nonpositive_anomalous_speed_is_excluded_and_counted() -> None:
    t1 = [
        {
            "name": "NEG",
            "quality": 1,
            "inclination_deg": 60.0,
            "e_inclination_deg": 2.0,
            "L36_gsun": 10.0,
            "MHI_gsun": 1.0,
        }
    ]
    # Deep outermost point (g_bar ~ 4e-13) with v_bar above v_obs.
    t2 = [
        {
            "name": "NEG",
            "rad_kpc": 100.0,
            "vobs_kms": 40.0,
            "e_vobs_kms": 2.0,
            "vgas_kms": 0.0,
            "vdisk_kms": math.sqrt(2.0) * 50.0,
            "vbul_kms": 0.0,
        }
    ]
    b_res = mod.channel_b(t1, t2, 0.3)
    assert b_res["summary"]["n_nonpositive_anomalous_speed2"] == 1
    assert b_res["summary"]["n_used"] == 0
    assert b_res["summary"]["a0_unweighted_log_mean_m_s2"] is None
    assert "empty_selection" in b_res["summary"]


def test_zero_tallies_reported_with_plus_one_fractions(result: dict) -> None:
    for key in ("primary_fraction_0p1", "sensitivity_fraction_0p3"):
        paired = result[key]["paired_common_set"]
        n = paired["bootstrap_replicates"]
        for side in ("le_zero", "ge_zero"):
            count = paired[f"count_log10_ratio_{side}"]
            frac = paired[f"{side}_plus_one_fraction"]
            assert frac == pytest.approx((count + 1) / (n + 1))
            assert frac > 0.0


def test_verdict_rule_is_direction_neutral(result: dict) -> None:
    labels = {
        "TENSION_MATCHED_CHANNEL_B_ABOVE_CHANNEL_A",
        "TENSION_MATCHED_CHANNEL_B_BELOW_CHANNEL_A",
        "CONSISTENT_INTERVAL_CONTAINS_ZERO",
    }
    assert result["diagnostic_verdict"] in labels
    for label in labels:
        assert label in result["verdict_rule"]
    assert "not evidence for OPH" in result["verdict_rule"]
    assert mod._verdict(0.1, 0.2) == "TENSION_MATCHED_CHANNEL_B_ABOVE_CHANNEL_A"
    assert mod._verdict(-0.2, -0.1) == "TENSION_MATCHED_CHANNEL_B_BELOW_CHANNEL_A"
    assert mod._verdict(-0.1, 0.1) == "CONSISTENT_INTERVAL_CONTAINS_ZERO"
    assert mod._verdict(0.0, 0.1) == "CONSISTENT_INTERVAL_CONTAINS_ZERO"
    assert mod._verdict(-0.1, 0.0) == "CONSISTENT_INTERVAL_CONTAINS_ZERO"


def test_supersession_block_quantifies_both_diagnostics(result: dict) -> None:
    block = result["superseded_mixed_proxy_diagnostic"]
    committed = json.loads(
        (HERE / "receipts" / "sparc_deep_regime_diagnostic.json").read_text(
            encoding="utf-8"
        )
    )
    paired = committed["constant_consistency"]["paired_parent_galaxy_bootstrap"]
    assert block["mixed_proxy_log10_ratio_95pct"] == (
        paired["log10_ratio_btfr_over_rar_95pct"]
    )
    assert block["mixed_proxy_point_log10_ratio"] == (
        committed["constant_consistency"]["log10_ratio_btfr_over_deep"]
    )
    assert block["displacement_removed_dex"] == pytest.approx(
        block["mixed_proxy_point_log10_ratio"] - block["matched_point_log10_ratio"]
    )
    assert block["resolution_statement"]


def test_independent_verifier_passes() -> None:
    proc = subprocess.run(
        [sys.executable, str(HERE / "verify_matched_observable_independent.py")],
        capture_output=True,
        text=True,
        cwd=HERE,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert proc.stdout.startswith("PASS")


def test_exterior_shared_scale_and_mutated_galaxy():
    t1, t2 = synthetic_tables()
    for meta in t1:
        meta.update(dist_mpc=10, e_dist_mpc=1, disk_scale_kpc=1, hi_radius_kpc=3)
    groups = exterior_profile.exterior_rings(t1, t2)
    low, high = exterior_profile.scale_constraints(groups, width=0, k=0)
    assert low[0] ** 2 == pytest.approx(A0_TRUE, rel=1e-12, abs=0)
    assert high[0] ** 2 == pytest.approx(A0_TRUE, rel=1e-12, abs=0)
    assert exterior_profile.joint_witness(groups, width=2, k=0.01, a0=A0_TRUE)
    for ring in t2:
        if ring["name"] == t1[0]["name"]:
            ring["vobs_kms"] *= 2
    changed = exterior_profile.exterior_rings(t1, t2)
    assert exterior_profile.scale_gap(changed, width=1, k=1) > 0


def test_generic_enclosed_mass_checks_neighbours_and_repeated_radii():
    # M in arbitrary units is r V^2 here. Tied radii need the same M.
    rings = np.array([[1, 1, 2], [2, 4, 6], [1, 1, 1], [0, 0, 0], [0, 0, 0]])
    assert exterior_profile.minimum_error(
        lambda k: exterior_profile.monotone_mass_gap([(None, rings)], k)
    ) == pytest.approx(1)
    # Endpoints can enclose different masses in decreasing radius order only by
    # shifting measured speeds until the enclosed masses are ordered.
    rings = np.array([[1, 2], [4, 1], [1, 1], [0, 0], [0, 0]])
    assert exterior_profile.minimum_error(
        lambda k: exterior_profile.monotone_mass_gap([(None, rings)], k)
    ) == pytest.approx((4 - np.sqrt(2)) / (1 + np.sqrt(2)))


def test_held_compact_and_force_predictions_use_only_baryons():
    t1, t2 = synthetic_tables()
    for meta in t1:
        meta.update(dist_mpc=10, e_dist_mpc=1, disk_scale_kpc=1, hi_radius_kpc=3)
    galaxy, rings = exterior_profile.exterior_rings(t1, t2)[0]
    scales = (A0_TRUE, A0_TRUE)
    prediction = exterior_profile.speed_envelopes(galaxy, rings, 0, scales)
    for pair in prediction.values():
        np.testing.assert_allclose(pair[0], rings[1], rtol=2e-12)
        np.testing.assert_array_equal(pair[0], pair[1])
    perturbed = rings.copy()
    perturbed[1] *= 2
    for key, pair in exterior_profile.speed_envelopes(
        galaxy, perturbed, 0, scales
    ).items():
        np.testing.assert_array_equal(pair, prediction[key])
    perturbed[0] *= 1.5
    extended = exterior_profile.speed_envelopes(galaxy, perturbed, 0, scales)
    np.testing.assert_array_equal(extended["compact_mass"], prediction["compact_mass"])
    assert np.all(extended["local_force"] > prediction["local_force"])
    with pytest.raises(ValueError, match="positive acceleration"):
        exterior_profile.speed_envelopes(galaxy, rings, 1, (A0_TRUE, 0))


def test_exterior_projection_bounds_contain_independent_physical_unit_calculation():
    t1, t2 = synthetic_tables()
    galaxy = t1[0]
    galaxy.update(dist_mpc=10, e_dist_mpc=0.75, disk_scale_kpc=1, hi_radius_kpc=3)
    rings = exterior_profile.exterior_rings([galaxy], t2[:25])[0][1]
    scales = (0.8 * A0_TRUE, 1.1 * A0_TRUE)
    bound = exterior_profile.speed_envelopes(galaxy, rings, 2, scales)
    for distance in (8.5, 10, 11.5):
        distance_ratio = distance / galaxy["dist_mpc"]
        for ml in (0.4, 0.6):
            radius = rings[0] * distance_ratio * base.KPC_M
            baryon_sq = (rings[3] + ml * rings[4]) * distance_ratio * base.KM**2
            mass = (
                (ml * galaxy["L36_gsun"] + base.GAS_HELIUM * galaxy["MHI_gsun"])
                * 1e9
                * base.M_SUN
                * distance_ratio**2
            )
            for a0 in scales:
                force = np.sqrt(baryon_sq + radius * np.sqrt(baryon_sq / radius * a0))
                compact = np.sqrt(baryon_sq + np.sqrt(base.G_SI * mass * a0))
                for model, v in (("local_force", force), ("compact_mass", compact)):
                    for angle in (56, 60, 64):
                        # Catalogue correction conserves the projected line-of-sight speed.
                        speed = (
                            v
                            / base.KM
                            * np.sin(np.radians(angle))
                            / np.sin(np.radians(60))
                        )
                        assert np.all(speed >= bound[model][0] - 1e-11)
                        assert np.all(speed <= bound[model][1] + 1e-11)


def test_broad_inclination_box_retains_physical_deprojection_and_shared_witness():
    t1, t2 = synthetic_tables()
    galaxy = dict(
        t1[0],
        dist_mpc=10,
        e_dist_mpc=0.5,
        disk_scale_kpc=1,
        hi_radius_kpc=3,
        inclination_deg=59.0,
        e_inclination_deg=32.0,
    )
    groups = exterior_profile.exterior_rings([galaxy], t2[:25])
    low, high, _, _ = exterior_profile.nuisance_bounds(galaxy, 2)
    assert 0 < low < 1 and np.isposinf(high)
    witness = exterior_profile.joint_witness(
        groups, 2, 0.01, A0_TRUE, model="local_force"
    )
    assert witness and 0 < witness[0]["inclination_deg"] <= 90
    assert witness[0]["maximum_absolute_velocity_residual_in_quoted_errors"] <= 0.01


def test_external_witness_reprojects_every_held_ring_in_original_sparc_frame():
    transfer = json.loads((HERE / "receipts/held_galaxies.json").read_text())[
        "compact_exterior_profile"
    ]["paired_baryon_source_transfer"]
    two_boxes = transfer["geometry_and_calibration_sensitivity"]["two_error_box"]["local_force"]
    baseline = two_boxes["shared_witness_after_omitting_limiting_ring"]
    settings = {name: (d, i, ml) for name, d, i, ml in baseline["values"]}
    external = transfer["external_geometry_sensitivity"]
    assert external["Halpha_inclination_deg_and_quoted_error"]["DDO154"] == [59, 32]
    fits = external["matched_catalogue_controls"]["both"]
    for row in fits["matched_galaxy_witnesses"]:
        settings[row["galaxy"]] = (row["distance_mpc"], row["inclination_deg"], row["disk_mass_to_light"])
    tables = base.read_table1(), base.read_table2()
    groups = exterior_profile.exterior_rings(*tables)
    largest, total = 0.0, 0
    for galaxy, (radius, speed, error, gas, disk) in groups:
        name = galaxy["name"]
        distance, tilt, ml = settings[name]
        dc, de = external["TRGB_distance_Mpc_and_quoted_error"].get(name, (galaxy["dist_mpc"], galaxy["e_dist_mpc"]))
        ic, ie = external["Halpha_inclination_deg_and_quoted_error"].get(name, (galaxy["inclination_deg"], galaxy["e_inclination_deg"]))
        assert abs(distance - dc) <= 2 * de + 1e-9
        assert abs(tilt - ic) <= 2 * ie + 1e-9 and 0.4 <= ml <= 0.6
        # Work in SI units at the returned physical geometry and recover the
        # catalogue deprojection. Do not call the forecast producer or its bounds.
        ratio = distance / galaxy["dist_mpc"]
        vbar2 = (gas + ml * disk) * ratio * 1e6
        r_m = radius * ratio * base.KPC_M
        gbar = vbar2 / r_m
        physical = np.sqrt(r_m * (gbar + np.sqrt(gbar * transfer["scale_m_s2"])))
        projected = physical / 1e3 * np.sin(np.radians(tilt)) / np.sin(np.radians(galaxy["inclination_deg"]))
        largest = max(largest, np.max(abs(projected - speed)/error))
        total += len(speed)
    assert len(settings) == len(groups) == 41 and total == 151
    assert largest == pytest.approx(fits["maximum_residual_over_solved_galaxies"], abs=1e-9)
    assert largest < transfer["quoted_velocity_error_threshold"]
