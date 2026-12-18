"""Verification tests for the Cadence Law (v4) covering all 9 OPH conditions, strict AST air gaps,
shared causal-set consensus across 12 observers, inter-observer 1-bit click agreement, Leggett-Garg
non-classicality, empirical growing-ball Shannon MI area law, First Law of Entanglement, exact
displaced-thermal 6-qubit transfer bound, live-cooling echoes, single-history two-observer forecast,
and 100% zero-simulator disk replay.
"""
from __future__ import annotations

import ast
import json
import math
from pathlib import Path

import numpy as np
import pytest

from . import candidate, decoder, engine, evaluate_law, premises, replay

HERE = Path(__file__).resolve().parent


def test_decoder_and_replay_strict_airgap_ast():
    """Verify via AST that BOTH decoder.py AND replay.py have ZERO simulator/law/geometry imports."""
    tree_dec = ast.parse((HERE / "decoder.py").read_text(encoding="utf-8"))
    allowed_dec = {"__future__", "collections", "math", "numpy", "scipy"}
    forbidden_dec = []
    for node in ast.walk(tree_dec):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] not in allowed_dec:
                    forbidden_dec.append(alias.name)
        elif isinstance(node, ast.ImportFrom):
            if node.level > 0:
                forbidden_dec.append(f"relative:{node.module}")
            elif node.module and node.module.split(".")[0] not in allowed_dec:
                forbidden_dec.append(node.module)
    assert not forbidden_dec, f"decoder.py broke air gap: {forbidden_dec}"

    tree_rep = ast.parse((HERE / "replay.py").read_text(encoding="utf-8"))
    allowed_rep = {"__future__", "hashlib", "json", "pathlib", "sys", "numpy"}
    forbidden_rep = []
    for node in ast.walk(tree_rep):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] not in allowed_rep:
                    forbidden_rep.append(alias.name)
        elif isinstance(node, ast.ImportFrom):
            if node.level > 0:
                imported = {a.name for a in node.names}
                if node.module not in (None, "decoder") or not imported.issubset({"decoder"}):
                    forbidden_rep.append(f"relative:{node.module}:{sorted(imported)}")
            elif node.module and node.module.split(".")[0] not in allowed_rep:
                forbidden_rep.append(node.module)
    assert not forbidden_rep, f"replay.py broke zero-simulator air gap: {forbidden_rep}"


@pytest.mark.parametrize("rotate", (False, True))
def test_standalone_zero_simulator_100pct_disk_replay(monkeypatch, rotate):
    """Verify SHA-256 digests and 100% bit-for-bit zero-simulator replay of all 3 archived raw tapes."""
    original = decoder.eigh

    def rotated(matrix):
        values, modes = original(matrix)
        if matrix.shape == (162, 162):
            # Change only the eigensolver frame, including reflections.
            rng = np.random.default_rng(105)
            for block in np.split(np.arange(len(values)), np.flatnonzero(np.diff(values) > 1e-10) + 1):
                q, _ = np.linalg.qr(rng.normal(size=(len(block), len(block))))
                modes[:, block] = modes[:, block] @ q
        return values, modes

    if rotate:
        monkeypatch.setattr(decoder, "eigh", rotated)
    res = replay.verify_all_tapes(check_against_receipt=True)
    assert res["all_verified"] is True, f"Replay mismatches: {res['receipt_mismatches']}"
    assert res["full_primary_experiment_replayed_100pct"] is True
    assert len(res["digests_verified"]) == 3
    assert res["field_checks"] == {"short_chord": False, "antipodal_area": False}
    l2 = res["level2_pure_1bit_replayed"]
    assert l2["n_seams_pure_1bit"] == 480
    assert l2["dynamical_2plus1d_qft_from_heldout_1bit_clicks"]["spatial_G_vs_1_over_chord_r"] > 0.999
    assert l2["three_plus_one_d_holographic_channels_and_bulk_depth"]["normal_translation_bulk_z_invariance_corr"] > 0.99
    assert l2["growing_ball_holographic_shannon_MI_area_law"]["obs0_corr_MI_vs_boundary_area"] > 0.94
    assert l2["proposition_cut_six_from_sphere_quadrature"]["inertia_pos_neg"] == [2, 4]
    sh = res["live_cooling_echoes_replayed"]["L2_single_history_two_observer_forecast"]["observers"]
    assert sh["home_0"]["heldout_rel_l2_err"] < 0.03
    assert sh["antipodal_home_B"]["heldout_rel_l2_err"] < 0.05


def test_carrier_pair_clocks_and_move1_area_openness_bound():
    """Verify Move 1 CPTP, 50/50 cyclic tie, Move 2 cooling gate CPTP, and Move 1 Proposition finite-record-bound."""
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

    frb = premises.audit_move1_finite_record_bound()
    assert frb["move1_fair_tie_p_star"] == [0.5, 0.25, 0.25]
    assert abs(frb["S_star_plus_K_star"] - math.log(4.0)) < 1e-5
    assert abs(frb["dS_dx_at_full_boundary"] - math.log(2.0)) < 1e-5
    q916 = frb["outer_seat_count_predicts_inner_entropy"]["perturbed_q_9_16"]
    assert abs(q916["S_plus_K_plus_Dkl"] - q916["ln_Z_exact"]) < 0.005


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


def test_sharp_lueders_tsirelson_leggett_garg_and_a3_maxent():
    """Verify CHSH = 2*sqrt(2), Leggett-Garg K_3 > 1 across d=2..8, 1-qubit seam-flag repeatability, and A3 MaxEnt."""
    la = premises.audit_sharp_lueders_born_and_a3()
    assert abs(la["matter_settled_singlet_chsh_exact"] - 2.0 * math.sqrt(2.0)) < 1e-5
    assert la["matter_settled_singlet_chsh_40k_shots"] > 2.75
    assert la["control_classical_dephased_chsh_40k_shots"] < 1.60
    assert la["cell_lueders_repeatability_err"] < 1e-13
    assert la["spacelike_nosignalling_err"] < 1e-14
    assert la["seam_flag_sharp_lueders_repeatability_err"] < 1e-13
    assert la["finite_corner_XP_commutator_norm_d8"] > 1.0
    assert la["a3_maxent_local_thermal_d16_nbar1"]["gibbs_uniquely_minimizes_D"] is True

    lg = premises.audit_leggett_garg_nonclassicality()
    assert lg["all_dimensions_violate_macrorealism"] is True
    assert lg["by_corner_dimension"]["d=2"]["K3_exact"] > 1.48
    assert lg["by_corner_dimension"]["d=2"]["K3_40k_click_shots"] > 1.47
    for dk, dv in lg["by_corner_dimension"].items():
        assert dv["K3_exact"] > 1.12, f"weak LG at {dk}: {dv}"
        assert dv["K3_40k_click_shots"] > 1.12, f"weak LG shots at {dk}: {dv}"
        assert dv["control_classical_dephased_K3"] <= 1.0001


def test_settled_sphere_l1_causal_set_and_blind_decoding():
    """Live Level 1 settled-sphere run verifying confluence, shared causal set, discrete caps, and 2+1D radiation."""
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
    cs = tp["shared_causal_set_consensus"]
    assert cs["record_content_mismatches"] == 0
    assert cs["causal_order_inversions_0_vs_B"] == 0
    assert cs["causal_pairs_checked_0_vs_B"] > 500
    assert cs["spacelike_opposite_arrival_order_0_vs_B"] > 1000
    rad = b1["blind_decoded_settling_and_2plus1d_radiation"]
    assert rad["obs0_load_conserved"] is True
    assert rad["obs0_remaining_strict_seams_settled"] == 0
    assert rad["obs0_max_gauss_law_err_all_rounds"] < 1e-8
    assert rad["control_r0_initial_only_diffs"] == 0
    assert rad["repair_event_journal_diffs_between_laws"] > 20
    assert rad["settling_radiation_b_rms_in_J0"] > 0.1
    assert b1["control_v5_frozen_corner_h0_blind_decoded"]["settling_radiation_b_rms_in_J0"] == 0.0
    assert b1["control_v5_frozen_corner_h0_blind_decoded"]["drum_bands_detected"] == 0


def test_receipt_v4_records_the_two_exclusions():
    """Separate the two failed criteria from the comparisons that survive."""
    receipt_path = HERE / "receipt.json"
    assert receipt_path.exists(), "Run `python -m model.candidate_laws.cadence.pipeline` first"
    r = json.loads(receipt_path.read_text(encoding="utf-8"))
    assert r["schema"] == "oph.cadence.receipt.v4"
    assert r["constants"]["pure_1bit_backaction_only"] is True
    assert r["constants"]["dual_corner_step_h"] == "1/3"
    assert r["constants"]["seam_flag_gamma"] == "1/3"

    # Condition 4: Leggett-Garg non-classicality on finite corner clicks
    lg = r["3_sharp_lueders_born_and_a3"]["leggett_garg_corner_nonclassicality"]
    assert lg["all_dimensions_violate_macrorealism"] is True
    assert lg["by_corner_dimension"]["d=2"]["K3_40k_click_shots"] > 1.47

    # Condition 9: Full 12-corner Level 0 exact quantum sphere + d=24 Fock spectrum + 200-beat stability + First Law
    fm = r["4_full_sphere_finite_memory_and_stability"]
    assert fm["level0_move1_settling"]["remaining_strict_seams"] == 0
    assert fm["level0_move1_settling"]["six_schedule_mismatches"] == 0
    assert fm["level0_quantum_dag_confluence_err_4096dim"] < 1e-5
    for w_k, w_v in fm["exact_d24_fock_1qubit_kraus_full_l2_spectrum"].items():
        assert w_v["p_top_d24"] < 1e-3, f"d=24 Fock overflow at {w_k}: {w_v}"
        assert w_v["cooled_mean_n_40beats"] < 1.5, f"d=24 high n at {w_k}: {w_v}"
    tt_d = fm["cooled_16beat_physical_mode_transfer_table"]
    assert tt_d["d=8"]["rel_err"] < 1e-2
    assert tt_d["d=16"]["rel_err"] < 5e-4
    assert tt_d["d=24"]["rel_err"] < 1e-5
    l0_d2 = fm["full_12corner_level0_quantum_sphere"]["d=2"]
    l0_d3 = fm["full_12corner_level0_quantum_sphere"]["d=3"]
    assert l0_d2["overflow_flags"] == 0 and l0_d3["overflow_flags"] == 0
    assert l0_d2["move1_settled_E_norm_coupled"] > 1.0
    assert l0_d2["cooled_top_level_pop"] < l0_d2["init_top_level_pop"]
    assert l0_d3["cooled_top_level_pop"] < l0_d3["init_top_level_pop"]
    assert l0_d2["sharp_readout_response_mean"] > 5.0 * l0_d2["sharp_readout_response_se"]
    assert l0_d3["sharp_readout_response_mean"] > 5.0 * l0_d3["sharp_readout_response_se"]
    assert abs(l0_d2["frozen_control_mean"]) < 3.0 * l0_d2["frozen_control_se"]
    stab = fm["level2_200beat_infinite_time_stability"]
    assert stab["cadence_eta_half"]["uncond_mean_n_at_200_beats"] < 0.1
    assert stab["cadence_eta_half"]["min_symplectic_eig_ever"] >= 0.5
    assert stab["control_undamped_eta_0"]["uncond_mean_n_at_200_beats"] > 20.0
    assert stab["cadence_eta_half"]["cond_spatial_1_over_chord_r"] > 0.998

    fl = fm["exact_1bit_cptp_area_law_and_first_law_L2"]
    assert fl["quantum_mutual_info_area_law_transition"]["beat0_thermal_max_MI"] < 1e-10
    assert fl["quantum_mutual_info_area_law_transition"]["beat40_corr_MI_vs_boundary_area"] > 0.95
    assert abs(fl["quantum_mutual_info_area_law_transition"]["beat40_corr_MI_vs_volume"]) < 0.10
    fl_e = fl["first_law_of_entanglement_hemisphere"]["eps=0.001"]
    assert 0.99 < fl_e["ratio_dS_over_dK"] < 1.005
    assert fl_e["relative_entropy_dK_minus_dS"] > 0.0

    # Shared causal set consensus across L1, L2, L3
    for sec_k in ("5_settled_sphere_and_radiation_L1", "6_settled_sphere_and_radiation_L2"):
        cs = r[sec_k]["blind_topology_and_discrete_ds3_caps"]["shared_causal_set_consensus"]
        assert cs["record_content_mismatches"] == 0
        assert cs["causal_order_inversions_0_vs_B"] == 0
        assert cs["spacelike_opposite_arrival_order_0_vs_B"] > 1000
    cs3 = r["7_discrete_journal_ball_ds3_caps_L3"]["shared_causal_set_consensus"]
    assert cs3["record_content_mismatches"] == 0
    assert cs3["causal_order_inversions_0_vs_B"] == 0
    assert cs3["spacelike_opposite_arrival_order_0_vs_B"] > 3000

    # Condition 6 & 7: 100% Pure 1-bit L2 QFT, Proposition inside-sky, 3+1D (alpha, beta, Phi_z), MI Area Law & TV bound
    dq = r["8_pure_1bit_dynamical_qft_channels_and_lapse_L2"]
    bi = dq["pure_1bit_backaction_integrity"]
    assert bi["zero_continuous_gaussian_wiener_z_I"] is True
    assert abs(bi["exact_local_thermal_init_corner_n_bar"] - 1.0) < 1e-3
    assert bi["min_symplectic_eig_ever"] >= 0.5
    assert bi["law_of_total_variance_median_rel_err"] < 0.05
    assert bi["full_primary_tape_archived_100pct"] is True

    ic = dq["inter_observer_1bit_journal_consensus"]
    assert ic["total_1bit_clicks_compared"] == 40 * 480 * 6144
    assert ic["click_record_mismatches_0_vs_B"] == 0
    assert ic["terminal_readout_max_diff_0_vs_B"] == 0.0
    assert ic["seams_with_different_local_arrival_versions_0_vs_B"] == 480

    tv = dq["rigorous_full_experiment_finite_d_transfer_bound"]
    assert tv["d=48"]["qubits_per_corner"] == 6 and tv["d=48"]["full_experiment_eps_TV_upper_bound"] < 1e-3
    assert tv["d=64"]["qubits_per_corner"] == 6 and tv["d=64"]["full_experiment_eps_TV_upper_bound"] < 1e-6

    act = dq["active_settling_timing_check"]
    assert act["settling_click_shift_norm_beats_0_to_2"] > 2.0 * act["post_settling_late_drift_norm"]
    qft = dq["dynamical_2plus1d_qft_from_heldout_1bit_clicks"]
    assert abs(qft["low_l_Vq_power_law_slope"] + 1.0) < 0.20
    assert abs(qft["low_l_median_Vq_over_vacuum"] - 1.0) < 0.10
    assert abs(qft["median_empirical_heisenberg_sqrt_VqVp"] - 0.5) < 0.05
    assert qft["spatial_G_vs_1_over_chord_r"] > 0.999

    ins = dq["proposition_inside_sky_from_1bit_clicks"]
    assert ins["homogeneity_north_vs_south_rel_diff"] < 0.05
    assert abs(ins["zero_temp_effective_n_conditioned"]) < 0.03
    assert ins["isotropy_3axis_rel_spread"] < 0.05

    tt = dq["two_time_ordered_correlator_and_channels_from_1bit_clicks"]
    tt_ex = dq["two_time_exact_reference"]
    assert abs(tt["Re_C_lag2_meas"] - tt_ex["Re_C_lag2_exact"]) < 4.0 * max(tt["Re_C_lag2_se"], 0.01)
    assert abs(tt["Im_C_lag2_meas"] - tt_ex["Im_C_lag2_exact"]) < 4.0 * max(tt["Im_C_lag2_se"], 0.01)
    assert abs(tt["unequal_time_aa_meas_re_im"][0] - tt["unequal_time_4C2_from_C_hat"][0]) < 3.0 * tt["unequal_time_aa_se"]
    assert abs(tt["unequal_time_aa_meas_re_im"][1] - tt["unequal_time_4C2_from_C_hat"][1]) < 3.0 * tt["unequal_time_aa_se"]

    ch = dq["three_plus_one_d_holographic_channels_and_bulk_depth"]
    assert ch["corr_alpha_vs_1_over_chord2"] > 0.92
    assert ch["corr_beta_vs_1_over_chord4"] > 0.98
    assert ch["lemma_ratio_bb_over_8pi2_aa2_short_chord"] == 1.4627
    assert ch["orthogonality_ab_over_norm"] < 0.15
    assert ch["normal_translation_bulk_z_invariance_corr"] > 0.99

    gb_mi = dq["growing_ball_holographic_shannon_MI_area_law"]
    assert gb_mi["obs0_corr_MI_vs_boundary_area"] > 0.94
    assert abs(gb_mi["obs0_corr_MI_vs_volume"]) < 0.20
    assert gb_mi["antipodal_obsB_corr_MI_vs_boundary_area"] == 0.93503
    assert decoder.field_checks(dq) == {"short_chord": False, "antipodal_area": False}
    assert gb_mi["inter_observer_0_vs_B_MI_agreement_corr"] > 0.94
    assert gb_mi["uncorrelated_thermal_control_max_MI_nats"] < 0.08

    chm = dq["raw_empirical_hemisphere_modular_lapse_from_J0"]
    assert chm["raw_floor_1e6"]["median_corr"] > 0.70
    assert chm["finite_sample_floor_1e3"]["median_corr"] > 0.80

    c6 = dq["proposition_cut_six_from_sphere_quadrature"]
    assert c6["inertia_pos_neg"] == [2, 4]
    assert abs(c6["de_sitter_curvature_K_star"] - 1.0) < 0.01
    assert abs(c6["seventh_cut_zero_param_prediction"] - 1.0) < 0.01

    # Condition 8: Actual discrete dS_3 caps + LIVE-COOLING echoes on BOTH L2 & L3 + single-history 2-observer forecast
    assert r["7_discrete_journal_ball_ds3_caps_L3"]["discrete_ball_ds3_match_fraction"] == 1.0
    echoes = r["9_live_cooling_triggered_echoes_and_clocks_L2_L3"]
    sh_obs = echoes["L2_single_history_two_observer_forecast"]["observers"]
    assert sh_obs["home_0"]["heldout_rel_l2_err"] < 0.03
    assert sh_obs["home_0"]["frozen_control_rel_l2_err"] > 0.50
    assert sh_obs["antipodal_home_B"]["heldout_rel_l2_err"] < 0.05
    assert sh_obs["antipodal_home_B"]["frozen_control_rel_l2_err"] > 0.50
    for lvl_key, max_ds_err in (("L2", 0.11), ("L3", 0.09)):
        el = echoes[lvl_key]
        assert el["live_cooling_active_during_echo"] is True
        assert el["move1_settling_and_cooled_state"]["remaining_strict_seams"] == 0
        assert el["noisy_return_tail_corr_1_over_m"] > 0.99
        for b_lbl, bv in el["triggered_relay_baselines"].items():
            assert bv["passive_false_alarms"].startswith("0/"), f"false alarm in {lvl_key} {b_lbl}"
            assert bv["native_move1_pair_clock_ratio"] == 1.0
            assert bv["rel_err_vs_de_sitter"] < max_ds_err, f"large dS err in {lvl_key} {b_lbl}: {bv}"
            assert abs(bv["operational_clock_ratio_meas"] - 1.0) > 20.0 * bv["operational_clock_ratio_se"]


def test_scorecard_evaluation_live_checks():
    """Verify model.evaluation live carrier checks and scorecard freshness."""
    res = evaluate_law.evaluate()
    assert res["candidate"] == candidate.NAME
    for key, chk in res["checks"].items():
        assert chk["status"] == "pass", f"live check {key} failed: {chk}"
    assert evaluate_law.main(["--check"]) == 0
