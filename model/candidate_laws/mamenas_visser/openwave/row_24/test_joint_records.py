"""Independent checks of complete banks, the lifetime implication and flavour inversion."""

import json
from fractions import Fraction

import numpy as np

from .__main__ import ROOT, SOURCES, contrast, mixture_vertices, run


def original(key):
    return json.loads((ROOT / SOURCES[key] / "results.json").read_text())


def test_vertices_recover_known_simplex_and_ratio_order():
    # Pure first calibration, then a mixed first/second calibration.
    standards = np.array([[[.5,.5],[0,0],[0,0]], [[.8,.8],[.4,.4],[0,0]],
                          [[.9,.9],[.5,.5],[.2,.2]]])
    q = np.array([[.125,.125],[.3,.3],[.45,.45]])
    vertices, pred = mixture_vertices(standards, q)
    target = (Fraction(1,4), Fraction(1,4), Fraction(1,2))
    for i,t in enumerate(target):
        assert min(v[i] for v in vertices) <= t <= max(v[i] for v in vertices)
    assert pred[0] <= .45 <= pred[1] and pred[1]-pred[0] < 1e-7
    # A single undifferentiated meter leaves all three species assignments possible.
    flat = np.full((3,3,2), .25)
    v, _ = mixture_vertices(flat, np.full((3,2), .25))
    assert {(1,0,0), (0,1,0), (0,0,1)}.issubset(v)


def test_middle_daughter_and_constant_hazard_control():
    source = original("cold")
    n = source["shots_per_input"]
    station = source["readings"]["L13"]["stations"][0]
    actual = []
    for t in ("96", "192"):
        bank = station["arms"]["passive_matched"][t]["terminal_records"]
        row = next(r for r in bank if r["start_tag_mode"] == [2,0])
        cube = row["accepted_refused__tag__no_soft_resolved__Yplus_minus"]
        observed = sum(cube[flag][1][2][sign] for flag in range(2) for sign in range(2))
        # Independently read the same resonant line through the complete frequency bins.
        menu = source["readings"]["L13"]["neutral_menu_including_vacuum"]
        energies = source["readings"]["L13"]["charged_chart_energies"]
        index = min(range(len(menu)), key=lambda j: abs(menu[j]-(energies[2]-energies[1])))
        assert abs(menu[index]-(energies[2]-energies[1])) < 1e-8
        assert row["mode_counts_including_refusals"][index] == observed
        actual.append(observed)
    assert actual == [57397, 212738]
    assert contrast(actual,[n,n],[-2,1])[1] > .0877
    for b in (.15,.71,1):
        for q in (0,.01,.5,.94,1):
            one, two = b*(1-q), b*(1-q*q)
            assert two <= 2*one + 1e-14


def test_joint_species_scope_and_finite_exclusions():
    result = run()
    assert len(result["original_receipts"]) == len(SOURCES)
    for site in result["charged_endpoint_flavour"]:
        perms = site["e_mu_tau_permutation_angles_degrees"]
        assert len(perms) == 6
        ref = site["electron_heavy_reference"][2]
        assert all(v["mass_slot_probabilities"][2][1] > 2.9*ref for v in site["tags"].values())
        for order, angles in perms.items():
            alt = perms[order[0]+order[2]+order[1]]
            assert abs(angles["23"][0] + alt["23"][0] - 90) < 1e-10
    assert result["charged_recoil"]["passing_both_ratios"] == 0
    for bare, pairs, native in zip(result["distant_flavour_and_blank"],
                                   result["colour_pair_work_meter"],
                                   result["single_contact_weak_meter"], strict=True):
        assert bare["native"]["max_TV_bounds"][1] < .006
        assert bare["swap_phase"]["max_TV_bounds"][0] > .64
        assert pairs["native_depleted"] == 0 < pairs["changed_CE_meter_highest_yield"][1]
        assert native["native_exchange"]["remote_slot_change"] > 580_000
        assert native["native_exchange"]["remote_correct_pointer_and_change"] == 0
        assert native["lift_exchange"]["remote_correct_pointer_and_change"] > 242_000

