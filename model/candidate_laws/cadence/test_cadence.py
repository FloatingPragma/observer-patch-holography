"""Verification tests for the Cadence Law covering all 9 OPH conditions and strict air-gap integrity."""
from __future__ import annotations

import ast
import json
import math
from pathlib import Path

import numpy as np

from . import candidate, decoder, engine, evaluate_law, law, premises

HERE = Path(__file__).resolve().parent


def test_decoder_strict_airgap_ast():
    """Verify via AST that decoder.py imports ONLY stdlib, numpy, and scipy (zero simulator/law imports)."""
    tree = ast.parse((HERE / "decoder.py").read_text(encoding="utf-8"))
    allowed_roots = {"__future__", "collections", "math", "numpy", "scipy"}
    forbidden = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root not in allowed_roots:
                    forbidden.append(alias.name)
        elif isinstance(node, ast.ImportFrom):
            if node.level > 0:
                forbidden.append(f"relative:{node.module}")
            elif node.module:
                root = node.module.split(".")[0]
                if root not in allowed_roots:
                    forbidden.append(node.module)
    assert not forbidden, f"decoder.py broke air gap with forbidden imports: {forbidden}"


def test_carrier_and_cooling_seam_gate_cptp():
    """Verify Move 1 CPTP completeness, 50/50 cyclic tie, and Move 2 cooling seam gate exact CPTP for d=2..16."""
    res = premises.audit_carrier_and_pair_clocks()
    assert res["exterior_1024_cptp_err"] < 1e-13
    assert res["primary_49_cptp_max_err"] < 1e-13
    assert res["coherent_3kraus_49_cptp_err"] < 1e-13
    assert abs(res["isolated_seam_cyclic_round_p_stay"] - 0.5) < 1e-6
    assert abs(res["isolated_seam_cyclic_round_p_swap"] - 0.5) < 1e-6
    for d_key, err in res["cooling_seam_gate_cptp_err_by_d"].items():
        assert err < 1e-12, f"cooling seam gate CPTP defect at {d_key}: {err}"
    for q_key in ("q=1", "q=3", "q=4"):
        assert res["particle_paper_pair_clock"][q_key]["all_261_visit_rates_distinct"] is True
        assert res["particle_paper_pair_clock"][q_key]["min_2visit_unread_vs_copied_gap"] > 0.34


def test_gauge_forcing_and_z6_descent():
    """Verify OPH gauge forcing (12/12 port rank, A_5/2I holonomy, SU(3)xSU(2)xU(1) covariance, Z_6 descent)."""
    g = premises.audit_gauge_forcing(levels=(1, 2))
    assert g["observer_port_clicks"]["click_rank_12_ports"] == 12
    assert g["observer_port_clicks"]["bracket_rank"] == 11
    assert g["observer_port_clicks"]["max_cross_block_leak_157_programs"] < 1e-13
    assert g["observer_port_clicks"]["control_offblock_leak"] > 0.005
    cov = g["seam_channel_gauge_covariance"]
    assert cov["coherent_3kraus_all_8_SU3_err"] < 1e-13
    assert cov["coherent_3kraus_all_3_SU2_err"] < 1e-13
    assert cov["coherent_3kraus_U1Y_err"] < 1e-13
    for L_key in ("L1", "L2"):
        assert g["complete_sphere_closed_loops"][L_key]["rotations_A5"] == 60
        assert g["complete_sphere_closed_loops"][L_key]["double_cover_2I"] == 120
    assert g["z6_exterior_descent_32dim"]["z6_max_err_all_32_states"] < 1e-13
    assert g["z6_exterior_descent_32dim"]["all_color_singlets_integer_charge"] is True
    assert g["z6_exterior_descent_32dim"]["control_bad_Y_z6_err"] > 1.0


def test_sharp_lueders_tsirelson_and_a3_maxent():
    """Verify CHSH = 2*sqrt(2) on strict-settled singlet, 1-qubit seam-flag Lueders repeatability, and A3 MaxEnt."""
    la = premises.audit_sharp_lueders_born_and_a3()
    assert abs(la["matter_settled_singlet_chsh_exact"] - 2.0 * math.sqrt(2.0)) < 1e-5
    assert la["matter_settled_singlet_chsh_40k_shots"] > 2.75
    assert la["control_classical_dephased_chsh_40k_shots"] < 1.60
    assert la["cell_lueders_repeatability_err"] < 1e-13
    assert la["spacelike_nosignalling_err"] < 1e-14
    assert la["seam_flag_sharp_lueders_repeatability_err"] < 1e-13
    assert la["finite_corner_XP_commutator_norm_d8"] > 1.0
    assert la["a3_maxent_local_thermal_d16_nbar1"]["gibbs_uniquely_minimizes_D"] is True


def test_settled_sphere_l1_confluence_and_blind_decoding():
    """Live Level 1 settled-sphere run verifying confluence, blind topology, discrete caps, and 2+1D radiation."""
    b1 = engine.run_settled_sphere_bundle(1, post_rounds=64, seed=2026)["summary"]
    st = b1["settling_substrate"]
    assert st["remaining_strict_seams"] == 0
    assert st["settling_6sched_mismatches"] == 0
    assert st["journal_multi_sched_confluence"] is True
    assert st["causal_cone_membership_errors"] == 0
    tp = b1["blind_topology_and_discrete_ds3_caps"]
    assert tp["n_seams_decoded"] == 120
    assert tp["n_corners_decoded"] == 42
    assert tp["n_pentagons_decoded"] == 12
    assert tp["w_ball_spatial_axis_rank"] == 3
    assert tp["w_ball_exact_neighbor_frame_shift"] is True
    assert tp["discrete_ball_ds3_match_fraction"] > 0.98
    rad = b1["blind_decoded_settling_and_2plus1d_radiation"]
    assert rad["obs0_load_conserved"] is True
    assert rad["obs0_remaining_strict_seams_settled"] == 0
    assert rad["obs0_max_gauss_law_err_all_rounds"] < 1e-8
    assert rad["control_r0_initial_only_diffs"] == 0
    assert rad["repair_event_journal_diffs_between_laws"] > 20
    assert rad["settling_radiation_b_rms_in_J0"] > 0.1
    assert b1["control_v5_frozen_corner_h0_blind_decoded"]["settling_radiation_b_rms_in_J0"] == 0.0
    assert b1["control_v5_frozen_corner_h0_blind_decoded"]["drum_bands_detected"] == 0


def test_receipt_covers_all_nine_conditions_without_cheats():
    """Verify receipt.json satisfies all 9 core conditions cleanly from real settled-sphere runs."""
    receipt_path = HERE / "receipt.json"
    assert receipt_path.exists(), "Run `python -m model.candidate_laws.cadence.pipeline` first"
    r = json.loads(receipt_path.read_text(encoding="utf-8"))

    # Condition 9: Full 12-corner Level 0 finite-Hilbert-space quantum sphere + 200-beat L2 stability
    fm = r["4_full_sphere_finite_memory_and_stability"]
    assert fm["level0_move1_settling"]["remaining_strict_seams"] == 0
    assert fm["level0_move1_settling"]["six_schedule_mismatches"] == 0
    assert fm["level0_quantum_dag_confluence_err_4096dim"] < 1e-5
    assert fm["one_mode_d_convergence"]["d=8"]["rel_err"] < 1e-3
    assert fm["one_mode_d_convergence"]["d=16"]["rel_err"] < 1e-4
    l0_d2 = fm["full_12corner_level0_quantum_sphere"]["d=2"]
    l0_d3 = fm["full_12corner_level0_quantum_sphere"]["d=3"]
    assert l0_d2["overflow_flags"] == 0 and l0_d3["overflow_flags"] == 0
    assert l0_d2["cooled_top_level_pop"] < l0_d2["init_top_level_pop"]
    assert l0_d3["cooled_top_level_pop"] < l0_d3["init_top_level_pop"]
    assert l0_d2["sharp_readout_response_mean"] > 5.0 * l0_d2["sharp_readout_response_se"]
    assert l0_d3["traj_expectation_mean"] > 5.0 * l0_d3["traj_expectation_se"]
    assert abs(l0_d2["frozen_control_mean"]) < 3.0 * l0_d2["frozen_control_se"]
    stab = fm["level2_200beat_infinite_time_stability"]
    assert stab["cadence_eta_half"]["uncond_mean_n_at_200_beats"] < 0.1
    assert stab["control_undamped_eta_0"]["uncond_mean_n_at_200_beats"] > 10.0
    assert stab["cadence_eta_half"]["cond_low_l_err"] < 0.02
    assert stab["cadence_eta_half"]["cond_spatial_1_over_chord_r"] > 0.998

    # Condition 6 & 7: Dynamical 2+1D QFT & 3+1D (alpha, beta) from uncorrelated thermal start on settled L2
    dq = r["8_dynamical_2plus1d_qft_channels_and_raw_lapse_L2"]
    assert dq["unconditional_mean_n_after_cooling"] < 0.1
    qft = dq["dynamical_2plus1d_qft_from_heldout_clicks"]
    assert abs(qft["low_l_Vq_power_law_slope"] + 1.0) < 0.12
    assert abs(qft["low_l_median_Vq_over_vacuum"] - 1.0) < 0.12
    assert abs(qft["low_l_median_Vp_over_vacuum"] - 1.0) < 0.12
    assert abs(qft["median_empirical_heisenberg_sqrt_VqVp"] - 0.5) < 0.05
    assert qft["spatial_G_vs_1_over_chord_r"] > 0.998
    tt = dq["two_time_ordered_correlator_from_J0"]
    tt_ex = dq["two_time_exact_reference"]
    assert abs(tt["Re_C_lag2_meas"] - tt_ex["Re_C_lag2_exact"]) < 4.0 * max(tt["Re_C_lag2_se"], 0.01)
    assert abs(tt["Im_C_lag2_meas"] - tt_ex["Im_C_lag2_exact"]) < 4.0 * max(tt["Im_C_lag2_se"], 0.01)
    ch = dq["three_plus_one_d_holographic_channels_from_heldout_clicks"]
    assert ch["corr_alpha_vs_1_over_chord2"] > 0.90
    assert ch["corr_beta_vs_1_over_chord4"] > 0.95
    assert 0.75 < ch["lemma_ratio_bb_over_8pi2_aa2_short_chord"] < 1.25
    assert ch["orthogonality_ab_over_norm"] < 0.20

    # Condition 8: Actual discrete journal-ball dS_3 caps + noisy L3 triggered relay operational clock
    assert r["7_discrete_journal_ball_ds3_caps_L3"]["discrete_ball_ds3_match_fraction"] == 1.0
    rel = r["9_noisy_triggered_relay_operational_clock_L3"]
    assert rel["level3_move1_settling"]["remaining_strict_seams"] == 0
    assert rel["noisy_return_tail_corr_1_over_m"] > 0.78
    assert abs(rel["noisy_return_tail_slope"] + 1.0) < 0.08
    p6_14 = rel["triggered_relay_pairs"]["launches_6_14"]
    assert p6_14["passive_false_alarms"].startswith("0/")
    assert p6_14["rel_err_vs_de_sitter"] < 0.06
    assert abs(p6_14["operational_clock_ratio_meas"] - 1.0) > 20.0 * p6_14["operational_clock_ratio_se"]


def test_scorecard_evaluation_live_checks():
    """Verify model.evaluation live carrier checks and scorecard freshness."""
    res = evaluate_law.evaluate()
    assert res["candidate"] == candidate.NAME
    for key, chk in res["checks"].items():
        assert chk["status"] == "pass", f"live check {key} failed: {chk}"
    assert evaluate_law.main(["--check"]) == 0
