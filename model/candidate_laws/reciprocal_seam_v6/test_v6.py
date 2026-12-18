"""Fast automated tests for reciprocal seam v6, its scorecard, unified dynamics, and all ten research studies."""
from __future__ import annotations

import numpy as np
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam_v6 import evaluate_law as ev6
from model.candidate_laws.reciprocal_seam_v6.geometry import (
    build_magnetic_scalar_laplacian,
    build_monopole_u1_phases,
    build_scalar_laplacian,
    build_wilson_dirac,
    load_intrinsic_sphere,
    load_sphere,
)
from model.candidate_laws.reciprocal_seam_v6.research.causal_set.run import (
    build_panel_and_masked_recovery,
    run_part_a_confluence,
)
from model.candidate_laws.reciprocal_seam_v6.research.combined.run import (
    run_part1_unified_carrier,
    run_part2_sphere_settling,
    run_part3_combined_pentagon_and_nosig,
    run_part4_color_confinement_tournament,
    run_part5_static_mouth_census,
    run_part6_pure_fermion_baryon_bulk,
)
from model.candidate_laws.reciprocal_seam_v6.research.continuum_records.run import (
    run_2plus1d_observer_clicks,
    run_3plus1d_stable_particle_census,
)
from model.candidate_laws.reciprocal_seam_v6.research.desitter_observer.run import (
    run_part_b_returnpair_desitter,
    run_part_c_horizon_entropy_and_first_law,
)
from model.candidate_laws.reciprocal_seam_v6.research.dirac.run import group_multiplets, low_positive_spectrum
from model.candidate_laws.reciprocal_seam_v6.research.families.run import run as run_families
from model.candidate_laws.reciprocal_seam_v6.research.gauge_forcing.run import (
    check_closed_loops_v6,
    check_observer_clicks_v6,
    check_z6_exterior_algebra,
)
from model.candidate_laws.reciprocal_seam_v6.research.holography.run import run_test_2a, run_test_2b
from model.candidate_laws.reciprocal_seam_v6.research.mass.run import run_test_3a_gap, run_test_3b_ew_meissner
from model.candidate_laws.reciprocal_seam_v6.research.plaquettes.run import (
    extract_level2_two_plaquette_patch,
    run_test_5a_pure_gauge,
    run_test_5b_static_potential,
)


def test_scorecard_live_checks_pass_and_files_current():
    result = ev6.evaluate()
    assert all(c["status"] == "pass" for c in result["checks"].values())
    for path, text in ev6.outputs(result).items():
        assert path.read_text(encoding="utf-8") == text, f"{path.name} is stale; run evaluate_law --write"


def test_dirac_sphere_level2_multiplets_vs_controls():
    g = load_sphere(2)
    assert g["spin_check"]["gauss_bonnet_err"] < 1e-10
    assert g["spin_check"]["min_face_cos_half"] > 0.99

    H_full = build_wilson_dirac(g, mass=0.0, wilson_r=1.0, use_spin_connection=True, enrolled_only=False)
    mult = group_multiplets(low_positive_spectrum(H_full, k=20), tol=0.04)
    assert [m[1] for m in mult[:4]] == [2, 4, 6, 8]
    assert abs(mult[0][0] - 1.0) < 0.005
    assert abs(mult[1][0] - 2.0) < 0.01

    H_no_spin = build_wilson_dirac(g, mass=0.0, wilson_r=1.0, use_spin_connection=False, enrolled_only=False)
    mult_no_spin = group_multiplets(low_positive_spectrum(H_no_spin, k=10), tol=0.04)
    assert mult_no_spin[0][1] == 1 and abs(mult_no_spin[0][0] - 1.0) > 0.2

    H_v5_enr = build_wilson_dirac(
        g, mass=0.0, wilson_r=1.0, use_spin_connection=True, enrolled_only=True, restrict_giant_component=True
    )
    mult_enr = group_multiplets(low_positive_spectrum(H_v5_enr, k=10), tol=0.04)
    assert mult_enr[0][1] == 1


def test_holographic_normal_translation_level2():
    g = load_sphere(2)
    L_sc = build_scalar_laplacian(g, enrolled_only=False)
    vals, vecs = eigh(L_sc.toarray())

    r2a = run_test_2a(g, vals, vecs, mass=0.0, max_l=5)
    assert r2a["ward_l0_leakage"] < 1e-22
    assert r2a["corr_3d_coulomb"] > 0.995
    assert r2a["corr_3d_coulomb"] > r2a["corr_2d_log"] + 0.05

    r2b = run_test_2b(g, vals, vecs, mass_psi=2.0)
    j32 = r2b["j=3/2"]
    assert j32["corr_I_vs_kz"] > 0.95
    above = [pt for pt in j32["curve"] if pt["q"] >= 4.0]
    assert np.std([pt["I_bare_control"] for pt in above]) < 1e-6
    assert above[-1]["I_composite"] > 2.0 * above[0]["I_composite"]


def test_dynamical_mass_and_electroweak_meissner_level2():
    gap = run_test_3a_gap(levels=(1, 2))
    assert 1.0 < gap["2"]["kappa_c_lattice"] < 1.15
    scan = gap["2"]["gap_scan"]
    assert scan[0]["M_sphere"] == 0.0
    assert 0.0 < scan[3]["M_over_Lambda_UV"] < 0.02

    ew = run_test_3b_ew_meissner(level=2)
    assert all(abs(v) < 1e-12 for v in ew["symmetric_M0"].values())
    broken = ew["broken_custodial_M05"]
    assert abs(broken["photon_A"]) < 1e-12
    assert abs(broken["gluon_C1"]) < 1e-12
    assert broken["W1_boson"] > 1e-3 and broken["Z_boson"] > 1e-3
    assert abs(ew["mw2_over_mz2_custodial"] - 0.625) < 1e-5
    assert abs(ew["rho_parameter_custodial"] - 1.0) < 1e-5


def test_oriented_cyclic_three_families_vs_prop_cyclic_controls():
    fam = run_families(write_receipt=False)
    tilt = fam["tilt_band_3x3"]
    assert tilt["symmetric_control"]["distinct_count"] == 2
    assert tilt["symmetric_control"]["imag_norm"] < 1e-12
    last = tilt["tau_scan"][-1]
    assert last["min_gap_cyc"] > 1e-3
    assert abs(last["J_cyc"]) > 1e-3
    assert abs(last["J_pal"]) < 1e-11
    assert abs(last["J_sym"]) < 1e-11
    full_last = fam["full_12x12_cyc"][-1]
    assert full_last["min_gap"] > 0.05


def test_level2_two_plaquette_radiation_and_flux_splitting():
    patch = extract_level2_two_plaquette_patch()
    assert len(patch["patch_global"]) == 9 and len(patch["edges"]) == 10

    r5a = run_test_5a_pure_gauge(patch, E_max=4)
    assert r5a[0]["peak_radiated_dE_hex"] < 1e-12
    assert r5a[-1]["peak_radiated_dE_hex"] > 1.5

    r5b = run_test_5b_static_potential(patch, E_max=3)
    assert abs(r5b["0.0"]["3"]["max_single_seam_flux"] - 1.0) < 1e-6
    assert r5b["5.0"]["3"]["max_single_seam_flux"] < 0.60
    assert r5b["5.0"]["3"]["V_cyclic"] < 0.60 * r5b["0.0"]["3"]["V_cyclic"]


def test_pillar1_gauge_group_forcing_on_v6():
    clk = check_observer_clicks_v6()
    assert clk["click_rank_12_ports"] == 12
    assert clk["oriented_gateway_click_rank"] == 12
    assert clk["max_cross_block_leak_157_programs"] < 1e-13
    assert clk["oriented_gateway_max_cross_leak"] < 1e-13
    assert clk["spin2_trace_consistency_diff"] < 1e-13
    assert clk["control_offblock_leak"] > 5e-3

    lp = check_closed_loops_v6(levels=(1, 2))
    for L, n in (("1", 80), ("2", 320)):
        v6 = lp[L]["v6_complete_sphere"]
        assert v6["homes_reached"] == n
        assert v6["rotations_A5"] == 60
        assert v6["double_cover_2I"] == 120
        assert v6["unturned_sign_flips"] >= 1

    z6 = check_z6_exterior_algebra()
    assert z6["z6_kernel_max_error_on_all_32_states"] < 1e-12
    assert z6["all_color_singlets_integer_charge"] is True
    assert z6["control_bad_Y_z6_max_error"] > 1.5
    assert z6["control_bad_Y_all_integer"] is False


def test_pillar2_observer_clicks_and_3plus1d_bulk_particles():
    pa = run_2plus1d_observer_clicks(level=3)
    v6c = pa["v6_spin12_clicks"]
    v5c = pa["control_v5_15_16_punctured"]
    assert 0.95 < v6c["wavefront_speed_c"] < 1.05
    assert v6c["light_cone_corr"] > 0.999
    assert v6c["antipode_over_equator_focus"] > 10.0 * v5c["antipode_over_equator_focus"]

    pb = run_3plus1d_stable_particle_census(level=2)
    assert pb["channel_0_bare_2d_screen_fermion"]["propagates_in_3d_bulk"] is False
    assert pb["channel_1_3d_photon_J0"]["propagates_in_3d_bulk"] is True
    assert pb["channel_2_3d_massive_fermion_phi_psi"]["propagates_in_3d_bulk"] is True
    assert pb["channel_2_3d_massive_fermion_phi_psi"]["measured_vz"] < pb["channel_1_3d_photon_J0"]["measured_vz"]


def test_pillar3_consensus_causal_set_confluence_and_masked_recovery():
    pa = run_part_a_confluence(levels=(1,))
    assert pa["1"]["exact_confluence_all_schedules"] is True
    assert pa["1"]["max_receipt_shell_error"] == 0
    assert pa["1"]["oriented_cyclic_slot_ticks"]["corr_with_graph_distance"] > 0.95

    p3 = build_panel_and_masked_recovery(3)
    assert p3["masked_directed_recovered"] == 42
    assert p3["withheld_X_recovered"] == 7
    assert p3["hahn_banach_4d_margin"] > 0


def test_pillar4_desitter_returnpair_and_horizon_area_law():
    pb = run_part_b_returnpair_desitter()
    assert pb["exact_v6_table"]["is_3plus1d_desitter"] is True
    assert pb["exact_v6_table"]["max_desitter_120pair_heldout_err"] < 1e-10
    assert pb["finite_shot_N200k_clicks"]["is_3plus1d_desitter"] is True
    assert pb["finite_shot_N200k_clicks"]["max_desitter_120pair_heldout_err"] < 0.08
    assert pb["control_planar_2d_spatial_eigs"][0] < 1e-10
    assert pb["control_decohered_120pair_err"] > 0.5

    pc = run_part_c_horizon_entropy_and_first_law(level=2)
    assert pc["corr_S_vac_vs_horizon_perimeter"] > 0.95
    assert abs(pc["control_thermal_vs_perimeter"]) < 0.15
    assert pc["hemisphere_symmetry_max_diff"] < 1e-6
    assert pc["first_law_scan"][0]["ratio_dS_over_dK"] > 0.85
    assert all(x["relative_entropy_dK_minus_dS"] > 0.0 for x in pc["first_law_scan"])


def test_unified_carrier_settling_and_six_schedule_confluence():
    p1 = run_part1_unified_carrier()
    assert p1["exterior_1024_cptp_err"] < 1e-13
    assert p1["h7_49_cptp_err"] < 1e-13
    assert p1["h7_superop_diff_vs_v5"] < 1e-13
    assert p1["all_1024_load_conservation_errors"] == 0
    assert p1["all_1024_charge_conservation_errors"] == 0

    p2 = run_part2_sphere_settling(levels=(1, 2))
    for L, n in (("1", 80), ("2", 320)):
        for sp in ("h7", "exterior32"):
            r = p2[L][sp]
            assert r["settled_quiet"] is True
            assert r["mu_monotone_violations"] == 0
            assert r["load_conserved"] is True
            assert r["charge_conserved"] is True
            assert r["observer0_reached_cells"] == n
            assert r["six_schedule_mismatches"] == 0


def test_combined_pentagon_nosignalling_confinement_mouth_and_baryon():
    p3 = run_part3_combined_pentagon_and_nosig(loop_cutoff=1)
    assert p3["cptp_01_err"] < 1e-12
    assert p3["cptp_23_err"] < 1e-12
    assert p3["nosignalling_t0_err"] < 1e-13
    assert p3["chiral_condensate_sigma3_sq"] > p3["control_mu0_zero"]["chiral_condensate_sigma3_sq"]
    # For loop_cutoff=1 (m_loop in {-1, 0, +1}), the operator norm of cos(Phi) is 1/sqrt(2) ~ 0.7071.
    assert p3["plaquette_cos_Phi_em"] > 0.65
    assert p3["seam01_click_contrast_vac_vs_dipole"] > 0.30
    curve = p3["causal_propagation_to_seam23"]
    assert curve[0]["tvd_seam23_write_effect"] < 1e-12
    assert curve[3]["tvd_seam23_write_effect"] > 0.05

    p4 = run_part4_color_confinement_tournament()
    assert p4["M1_far_string_tension"] == 0.0
    assert abs(p4["M3_string_tension_sigma"] - 2.0 / 3.0) < 1e-5
    assert p4["M3_linearity_r"] > 0.999999
    bt = p4["two_cell_baryon_tournament"]
    assert bt["C1_load_evening_only"]["binding_3dE1_minus_dE_baryon"] < -1.0
    assert bt["M3_SU3_seam_flux"]["su3_invariance_err"] < 1e-12
    assert bt["M3_SU3_seam_flux"]["binding_3dE1_minus_dE_baryon"] > 0.2

    p5 = run_part5_static_mouth_census()
    assert p5["shared_seam_slot_mismatch_count"] == 400
    assert p5["max_hermiticity_err"] < 1e-13
    assert p5["max_cyclic_relabel_err"] < 1e-13
    assert p5["max_parity_conjugation_err"] < 1e-13
    assert p5["cells_with_3_distinct_sym_control"] == 104
    assert p5["cells_with_3_distinct_static_H_mouth"] == 320
    assert p5["cells_with_nonzero_CP_commutator"] == 216
    assert abs(p5["sample_equilateral_cell"]["J_CP"]) > 0.01

    p6 = run_part6_pure_fermion_baryon_bulk()
    assert p6["bare_1f_weight_above_3E0"] < 1e-6
    assert p6["baryon_3f_weight_above_3E0"] > 0.99
    assert p6["continuum_broadening_ratio"] > 5.0


def test_zero_coordinate_d1b_multiplets_g2_and_720deg():
    from scipy.sparse.linalg import eigsh

    g2 = load_intrinsic_sphere(2, use_yamabe=True)
    assert g2["intrinsic_zero_coordinate"] is True
    assert g2["spin_check"]["gauss_bonnet_err"] < 1e-10
    H2 = build_wilson_dirac(g2, mass=0.0, wilson_r=1.0)
    mult = group_multiplets(low_positive_spectrum(H2, k=20), tol=0.03)
    assert [m[1] for m in mult[:4]] == [2, 4, 6, 8]
    assert abs(mult[0][0] - 1.0) < 0.002

    # OW-05 gyromagnetic ratio g ~ 2 under exact quantized magnetic flux Q_m = 1 on Level 2 D1b
    A1 = build_monopole_u1_phases(g2, 1)
    H2_B = build_wilson_dirac(g2, mass=0.0, wilson_r=1.0, u1_phases=A1)
    L2_B = build_magnetic_scalar_laplacian(g2, u1_phases=A1)
    e0_d = float(np.sort(np.abs(eigsh(H2_B, k=10, sigma=0.0, which="LM", return_eigenvectors=False)))[0])
    e0_sc_sq = float(np.mean(np.sort(np.real(eigsh(L2_B, k=4, sigma=-1e-4, which="LM", return_eigenvectors=False)))[:2]))
    g_val = 2.0 * (1.0 - (e0_d ** 2) / e0_sc_sq)
    assert abs(g_val - 2.0) < 0.01


def test_law_mutation_search_m9_hand_projector_and_monotonic_lineage():
    from model.candidate_laws.reciprocal_seam_v6.research.law_search.run import run_mouth_mutation_sweep

    sweep = run_mouth_mutation_sweep()
    m0 = next(m for m in sweep if m["name"] == "M0_sym_star_lam0")
    m9 = next(m for m in sweep if m["name"] == "M9_hand_plus_proj_lam1")
    assert m0["cells_3_distinct"] == 104
    assert m9["cells_3_distinct"] == 320
    assert m9["max_cyclic_relabel_err"] < 1e-13
    assert m9["max_parity_conj_err"] < 1e-13
    assert abs(m9["sample_J_CP"]) > 0.01
    assert abs(m9["sphere_2third_1third_log_ratio"] - m9["real_lepton_log_ratio"]) < 0.01
    assert abs(m9["sphere_mix_koide_Q"] - m9["real_koide_Q"]) < 0.01


def test_gen4_hadrons_gravity_modular_flux_and_l3_transfer():
    from model.candidate_laws.reciprocal_seam_v6.research.gen4_search.run import (
        run_part4b_dynamical_mass_hierarchy,
        run_part4c_su3_hadron_spectrum,
        run_part4d_gravity_modular_flux,
    )

    p4b = run_part4b_dynamical_mass_hierarchy()
    assert 0.55 < p4b["H1a_log_mass_ratio"] < 0.75
    assert 0.60 < p4b["H1a_predicted_koide_Q"] < 0.70
    r_nc = p4b["H1b_noncommuting_3x3_lyap_mean"]
    assert r_nc[0] < r_nc[1] < r_nc[2]

    p4c = run_part4c_su3_hadron_spectrum()
    assert p4c["baryon_heavier_than_meson"] is True
    assert p4c["singlet_meson_below_octet"] is True
    assert p4c["singlet_baryon_below_octet"] is True

    p4d = run_part4d_gravity_modular_flux()
    assert p4d["source_linearity_dK_ratios"] == [1.0, 2.0, 3.0]
    assert p4d["first_law_universality_scan"][0]["ratio_dS_over_dK"] > 0.99
    assert all(x["relative_entropy_dK_minus_dS"] > 0.0 for x in p4d["first_law_universality_scan"])


def test_v5_unmodified_fullerene_dirac_g2_coulomb_and_horizon():
    import math
    from numpy.polynomial.legendre import legval
    from scipy.linalg import eigh
    from scipy.sparse import csr_matrix
    from scipy.sparse.linalg import eigsh

    from model.candidate_laws.reciprocal_seam_v6.research.holography.run import group_scalar_shells

    # Strictly unmodified 12-port icosahedral carrier: raw unweighted N x N adjacency matrix A (zero C^2_spin, Omega, r, Yamabe)
    g2 = load_intrinsic_sphere(2, use_yamabe=False)
    n2 = g2["n"]
    ei2, ej2 = g2["ei"], g2["ej"]
    A2 = csr_matrix((np.ones(2 * len(ei2)), (np.concatenate([ei2, ej2]), np.concatenate([ej2, ei2]))), shape=(n2, n2)).toarray()
    ev2, vec2 = eigh(A2)
    neg2 = ev2 < 0.0
    assert int(neg2.sum()) == n2 // 2 - 3  # 157 closed-shell Dirac sea on Level 2 (12-pentagon topology)

    # 3+1D massless photon J_0 susceptibility & Coulomb 1/r fit
    a_bond = math.sqrt(16.0 * math.pi / (3.0 * math.sqrt(3.0) * n2))
    sc_e = 2.0 / (3.0 * a_bond)
    dE2 = ev2[~neg2][:, None] * sc_e - ev2[neg2][None, :] * sc_e
    U2, V2 = vec2[:, ~neg2], vec2[:, neg2]
    L_vals, L_vecs = eigh(build_scalar_laplacian(g2, enrolled_only=False).toarray())
    inv_sqrt_A = 1.0 / np.sqrt(g2["cell_area"])
    c_meas = np.zeros(6)
    c_coul = np.zeros(6)
    ward_l0 = None
    for ell, _lam, sl in group_scalar_shells(L_vals, max_l=5):
        W_sq = np.zeros_like(dE2)
        for col in sl:
            Y = L_vecs[:, col] * inv_sqrt_A
            M = U2.conj().T @ (Y[:, None] * V2)
            W_sq += M.real * M.real + M.imag * M.imag
        W_sq /= len(sl)
        if ell == 0:
            ward_l0 = float(np.sum(W_sq))
        else:
            c_meas[ell] = (2 * ell + 1) / (4.0 * math.pi * float(2.0 * np.sum(W_sq / dE2)))
            c_coul[ell] = 1.0
    assert ward_l0 is not None and ward_l0 < 1e-20
    th = np.linspace(0.35, 2.6, 12)
    r_coul = float(np.corrcoef(legval(np.cos(th), c_meas), legval(np.cos(th), c_coul))[0, 1])
    assert r_coul > 0.995

    # Exact Q_m = 1, 2 Atiyah-Singer 2-valley zero modes & g = 2.0 on raw A (Level 3)
    g3 = load_intrinsic_sphere(3, use_yamabe=False)
    n3 = g3["n"]
    ei3, ej3 = g3["ei"], g3["ej"]
    rows3 = np.concatenate([ei3, ej3])
    cols3 = np.concatenate([ej3, ei3])
    ph1 = build_monopole_u1_phases(g3, 1)
    ph2 = build_monopole_u1_phases(g3, 2)
    A3_1 = csr_matrix((np.concatenate([np.exp(1j * ph1), np.exp(-1j * ph1)]), (rows3, cols3)), shape=(n3, n3))
    A3_2 = csr_matrix((np.concatenate([np.exp(1j * ph2), np.exp(-1j * ph2)]), (rows3, cols3)), shape=(n3, n3))
    e1 = np.sort(np.real(eigsh(A3_1, k=12, sigma=0.0, which="LM", return_eigenvectors=False)))
    e2 = np.sort(np.real(eigsh(A3_2, k=14, sigma=0.0, which="LM", return_eigenvectors=False)))
    i1 = np.argsort(np.abs(e1))
    z1 = np.sort(e1[i1[:2]])
    gap1 = float(np.min(np.abs(e1[i1[2:]] - float(np.mean(z1)))))
    z2 = np.sort(e2[np.argsort(np.abs(e2))[:4]])
    assert abs(z1[-1] - z1[0]) < 1e-10
    g_l3 = 2.0 * (1.0 - ((float(np.mean(z2)) - float(np.mean(z1))) ** 2) / (gap1 ** 2))
    assert abs(g_l3 - 2.0) < 1e-3


def test_gen5_v5_minimal_chiral_annihilation_hadrons_lorentz_gravity():
    from model.candidate_laws.reciprocal_seam_v6.research.sm_gravity_closure.run import (
        run_part5a_chiral_unmodified_v5,
        run_part5b_chiral_weak_decay,
        run_part5c_antimatter_annihilation,
        run_part5e_hadrons_and_deuteron,
        run_part5f_lorentz_covariance,
        run_part5g_gravity_closure,
    )

    p5a = run_part5a_chiral_unmodified_v5()
    assert p5a["even_16L_count"] == 16 and p5a["odd_16barR_count"] == 16
    assert p5a["anomaly_Tr_Y"] < 1e-12 and p5a["anomaly_Tr_Y3"] < 1e-12
    assert p5a["anomaly_Tr_T3sq_Y"] < 1e-12 and p5a["anomaly_Tr_SU3_Y"] < 1e-12
    assert p5a["bloch_16L_gap_at_Kp_physical"] < 1e-10 and p5a["bloch_16L_gap_at_K_mirror"] > 3.0
    assert p5a["L3_hex_chiral_critical_min_bulk_E"] < 0.3 * p5a["L3_hex_chern_gapped_min_bulk_E"]

    p5b = run_part5b_chiral_weak_decay()
    assert p5b["chiral_v5_valley_Kp"]["P_decay_coincident_charged_plus_neutral"] > 0.9
    assert p5b["chiral_v5_valley_Kp"]["parity_asymmetry_A_PV"] < -0.4
    assert abs(p5b["vector_like_control"]["parity_asymmetry_A_PV"]) < 1e-12

    p5c = run_part5c_antimatter_annihilation()
    assert p5c["peak_annihilation_prob_to_0_pairs"] > 0.15
    assert p5c["conditional_neutral_radiation_E"] > 0.1
    assert p5c["max_energy_conservation_err"] < 1e-12

    p5e = run_part5e_hadrons_and_deuteron()
    assert p5e["IR_RG_evolved"]["all_6_sm_orderings_match"] is True
    assert p5e["IR_RG_evolved"]["neutron_Q_center_outer"][0] > 0.0
    assert p5e["IR_RG_evolved"]["neutron_Q_center_outer"][1] < 0.0
    assert p5e["deuteron_SD_bound"]["bound"] is True
    assert p5e["deuteron_SD_bound"]["quadrupole_Q_d"] > 0.01

    p5f = run_part5f_lorentz_covariance()
    assert all(b["rel_err_pct"] < 0.2 for b in p5f["boost_clock_dilation"])

    p5g = run_part5g_gravity_closure()
    assert p5g["G3_continuity_L2"]["continuity_residual"] < 1e-6
    assert p5g["G4_G6_equivalence_principle_L2"]["quark_lepton_eotvos_eta"] < 1e-12
    assert p5g["G4_G6_equivalence_principle_L2"]["seam_vs_site_shape_diff_pct"] < 0.5
    assert p5g["G5_ten_observer_recovery"]["rank"] == 10
    assert p5g["G5_ten_observer_recovery"]["control_6_observer_rank"] == 6
    assert all(1.98 < x["ratio_GR_over_Newton"] < 2.05 for x in p5g["OW26_OW27_geodesic_lensing_and_redshift"])
