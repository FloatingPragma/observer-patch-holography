"""Fast automated tests for reciprocal seam v6, its scorecard, unified dynamics, and all ten research studies."""
from __future__ import annotations

import numpy as np
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam_v6 import evaluate_law as ev6
from model.candidate_laws.reciprocal_seam_v6.geometry import (
    build_scalar_laplacian, build_wilson_dirac, load_sphere, su2_stereographic_frame,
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


def test_spin_lift_and_tangent_frame_near_the_chart_boundary():
    # Rotate a latitude just inside the chart through all azimuths. This
    # exercises the poorly conditioned sites independently of the eigensolver.
    _, _, _, basis = su2_stereographic_frame(np.eye(3))
    angle = np.arange(128) * (2 * np.pi / 128)
    z = -1 + 1.1e-6
    radius = np.sqrt((1 - z) * (1 + z))
    points = np.column_stack((radius * np.cos(angle), radius * np.sin(angle),
                              np.full_like(angle, z))) @ basis
    spin, u, v, _ = su2_stereographic_frame(points)
    assert np.max(abs(spin.conj().transpose(0, 2, 1) @ spin - np.eye(2))) < 1e-12
    assert np.max(abs(np.cross(u, v) - points)) < 1e-12


def test_south_chart_lift_matches_both_axes_and_normal():
    _, _, _, basis = su2_stereographic_frame(np.eye(3))
    angle = np.arange(64) * (2*np.pi / 64)
    z = -1 + np.resize([0., 1e-14, 7e-7, 1.1e-6], angle.shape)
    r = np.sqrt((1-z)*(1+z))
    points = np.column_stack([r*np.cos(angle), r*np.sin(angle), z]) @ basis
    s, u, v, _ = su2_stereographic_frame(points)
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    for axis, vector in zip(pauli, (u, v, points), strict=True):
        expected = np.einsum("ni,ijk->njk", vector @ basis.T, pauli)
        actual = s @ axis @ s.conj().transpose(0, 2, 1)
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)


def test_dirac_transport_across_south_chart(monkeypatch):
    from model.candidate_laws.reciprocal_seam_v6 import geometry

    original = load_sphere(1)
    embed = geometry.embed_sphere
    source = np.stack([original[key][0] for key in ("e1", "e2", "C")])
    rotation = source.T @ np.diag([1., -1., -1.]) @ original["B"]

    def rotated(nb, back):
        x, c, *rest = embed(nb, back)
        return x @ rotation, c @ rotation, *rest

    monkeypatch.setattr(geometry, "embed_sphere", rotated)
    changed = load_sphere(1)
    assert changed["C"][0] @ changed["B"][2] < -1 + 1e-12

    def observations(g):
        phases = dict(zip(zip(g["ei"], g["ej"]), g["omega_ij"]))
        phases.update({(b, a): w.conj() for (a, b), w in list(phases.items())})
        loops = [np.prod([phases[i, j] for i, j in zip(row, row[1:]+row[:1])])
                 for row in g["corner_loops"]]
        return np.r_[loops, np.linalg.eigvalsh(build_wilson_dirac(g).toarray())]

    np.testing.assert_allclose(observations(changed), observations(original), rtol=0, atol=1e-11)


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
