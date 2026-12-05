"""Compare the first method (exact: solve-maps.json, solve-turns.json, outcome-law.json, planted-terms.json) with
the second method (Collider kernel and complex doubles, second-method.json), with the registered terminal reader
(registered-reader-check.json) and with the independent recomputation (independent-check.json).

From the RER root, after the other scripts:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/mirror_birth/compare_methods.py

Writes compare-methods.json beside this file and stops on any disagreement.
"""
import sys

sys.dont_write_bytecode = True
import json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402
import numpy as np  # noqa: E402

HERE = C.HERE
FILES = ("solve-maps.json", "solve-turns.json", "outcome-law.json", "planted-terms.json", "second-method.json",
         "registered-reader-check.json", "independent-check.json")
maps, turns, law, planted, second, registered, independent = (json.loads((HERE / n).read_text()) for n in FILES)
out = {**C.header([C.LAW, C.STRICT_WRITE], local=FILES)}
MIRRORS = {"mirror x": list(C.MIRROR_X), "mirror y": list(C.MIRROR_Y)}
PREPARATIONS = {"DV": "double at A", "VD": "double at B"}
GROUPS = {"idle": "idle", "single turns": "single", "ordered pairs": "pairs"}       # names in the independent check
ARMS = ("mirror_arm", "same_exposure_arm")
gaps = {}

# 1 material terms of the kernel against the registered functions, all 49 stock pairs
terms = 0
for op, left, right, rows in second["kernel_material_terms"]["rows"]:
    if op == "repair":
        ref = [(t.left, t.right, int(2 * t.amplitude), t.collar, t.flux) for t in C.repair_terms(left, right, 0)]
    else:
        t = C.swap_term(left, right, 0)
        ref = [(t.left, t.right, int(2 * t.amplitude), None, t.flux)]
    got = [(a, b, halves, None if coin is None else (coin, collar), change) for a, b, halves, coin, collar, change in rows]
    assert sorted(ref, key=str) == sorted(got, key=str), (op, left, right)
    terms += len(got)
out["material_terms_equal"] = terms

# 2 solution spaces (diagnostics of the computation)
with_charge = maps["B_generators_and_charge_reader"]
first_improper = sorted(tuple(r["map"]) for r in with_charge["improper_maps_with_an_antiunitary_map"])
first_proper = sorted(tuple(r["map"]) for r in with_charge["proper_maps_with_a_unitary_map"])
s2, s3 = second["solution_spaces"], independent["A_code_maps"]
assert first_improper == sorted(map(tuple, s2["improper_with_charge"])) == sorted(
    map(tuple, independent["A_maps_keeping_the_charge_reader"]["antiunitary"])) == sorted(map(tuple, MIRRORS.values()))
assert first_proper == sorted(map(tuple, s2["proper_with_charge"])) == sorted(
    map(tuple, independent["A_maps_keeping_the_charge_reader"]["unitary"]))
assert maps["A_generators_alone"]["improper_maps"] == {
    "linear dim 0, unitary map no; antilinear dim 2, antiunitary map yes": 60}
assert maps["A_generators_alone"]["proper_maps"] == {
    "linear dim 2, unitary map yes; antilinear dim 0, antiunitary map no": 60}
assert s2["improper_unitary_excluded_by_a_trace"] == 60 and s2["improper_antiunitary_closed_form_residual"] < 1e-12
assert s2["dimension_of_the_generated_algebra"] == 13          # 25 = 13 + ...: commutant of M3 (+) M2 has dimension 2
assert s3["improper / linear / generators"] == {"dim 0, invertible False": 60}
assert s3["improper / antilinear / generators"] == {"dim 2, invertible True": 60}
assert s3["improper / antilinear / with charge"] == {"dim 1, invertible False": 58, "dim 2, invertible True": 2}
assert s3["proper / linear / with charge"] == {"dim 2, invertible True": 2, "dim 1, invertible False": 58}
inversion = (maps["A_generators_alone"]["port_inversion_of_the_row_solution"],
             with_charge["port_inversion_of_the_row_solution"])
assert [inversion[0]["linear_solution_dim"], inversion[0]["antilinear_solution_dim"]] == [0, 2] == [
    independent["A_port_inversion_nullity_generators"][k] for k in ("linear", "antilinear")]
assert [inversion[1]["linear_solution_dim"], inversion[1]["antilinear_solution_dim"]] == [0, 1] == [
    independent["A_port_inversion_nullity_with_charge"][k] for k in ("linear", "antilinear")]
assert turns["solution_spaces"] == {"linear dim 0, antilinear dim 0": 60}
out["solution_spaces"] = {
    "improper_maps_without_unitary_map": {"first_method_exact_solve": 60, "second_method_trace_certificate": 60,
                                          "smallest_trace_gap": s2["smallest_trace_gap"],
                                          "independent_recomputation_singular_values": 60},
    "improper_maps_with_antiunitary_map_on_generators": {"first_method": 60, "second_method_closed_form": 60,
                                                         "independent_recomputation": 60},
    "antilinear_solution_dimension": {"first_method": 2, "second_method": "commutant of an algebra of dimension 13 = 9 + 4",
                                      "independent_recomputation": 2},
    "improper_maps_with_antiunitary_map_and_charge_reader": [list(g) for g in first_improper],
    "proper_maps_with_unitary_map_and_charge_reader": [list(g) for g in first_proper],
    "port_inversion_linear_and_antilinear_dimension": {"generators_alone": [0, 2], "with_the_charge_reader": [0, 1]},
    "all_methods_name_the_same_maps": True}

# 3 static record
a = np.array(law["1_tables_float"]["single_owner_native"])
gaps["single_owner_table"] = float(np.max(abs(a - np.array(second["tables_float"]["single_owner_native"]))))
a = np.array(law["1_tables_float"]["connected_both_weak_lines_port_frame_p_at_A_q_at_B"])
gaps["connected_port_pairs"] = float(np.max(abs(a - np.array(
    second["tables_float"]["connected_both_weak_lines_port_frame_p_at_A_q_at_B"]))))
counts = {}
for name in MIRRORS:
    for row in law["1_static_record"][name]["comparisons"]:
        assert row["ends_kept_entries_that_differ"] == 0 and row["ends_exchanged_entries_that_differ"] == 0
        if row["reader"] in ("sharp", "connected"):
            other = second["static_record"][name][f"{row['preparation']} {row['reader']}"]
            assert other["nonzero_entries"] == row["ends_kept_entries"] and other["largest_native_minus_mirror"] < 1e-12
            counts[f"{name} {row['preparation']} {row['reader']}"] = row["ends_kept_entries"]
        if row["preparation"] == "DV":                         # the comparison without a plant, run again
            assert planted[name]["P0_no_plant"][row["reader"]] == {"entries": row["ends_kept_entries"],
                                                                   "entries_that_differ": 0}
    for label, readers in planted[name].items():
        if label.startswith(("P0", "P1r")):
            assert all(v["entries_that_differ"] == 0 for v in readers.values()), (name, label)
    assert planted[name]["P2_phase_i_on_the_coin_1_lower_upper_term"]["connected"]["entries_that_differ"] > 0
    assert all(v["entries_that_differ"] > 0 for v in planted[name]["P3_images_of_port_frame_1_and_5_exchanged"].values())
assert all(v["entries_that_differ"] > 0 for v in planted["mirror x"]["P1_term_R_y(pi/3)_on_B_same_in_both_arms"].values())
assert all(v["entries_that_differ"] == 0 for v in planted["mirror y"]["P1_term_R_y(pi/3)_on_B_same_in_both_arms"].values())
out["static_record"] = {"entries_equal_in_both_methods": counts,
                        "entries_compared_first_method": law["1_static_record"]["entries_compared_in_all"],
                        "entries_that_differ_between_arms": law["1_static_record"]["entries_that_differ_in_all"]}
assert out["static_record"]["entries_that_differ_between_arms"] == 0

# 4 turn records: both reflected arms, four computations
for key in PREPARATIONS:
    a = np.array(law["3_terminal_tables_float"]["tables"][key])
    gaps[f"terminal_tables_{key}"] = float(np.max(abs(a - np.array(second["tables_float"]["terminal_tables"][key]))))
agreed = {}
for name, g in MIRRORS.items():
    for key, prep in PREPARATIONS.items():
        for arm in ARMS:
            first = law["3_turn_records"][name][key][arm]
            other = second["turn_records"][f"{name} {key}"][arm]
            reg = registered["b_reflected_arms_on_registered_values"][key][name][arm]
            ind = independent["C_turn_records"][str(g)][prep][arm]
            for group, short in GROUPS.items():
                assert first[group]["trials_with_a_difference"] == other[group]["trials_with_a_difference"] \
                    == reg[group]["trials_with_a_difference_above_1e-12"] == ind[short]["trials_with_a_difference"]
                assert first[group]["entries_that_differ"] == other[group]["entries_that_differ"] \
                    == ind[short]["entries_that_differ"]
                for value in (other[group]["largest_difference"], reg[group]["largest_difference"], ind[short]["largest"]):
                    assert abs(first[group]["largest_difference"] - value) < 1e-12
            agreed[f"{name}, {prep}, {arm}"] = [first[group]["trials_with_a_difference"] for group in GROUPS]
        assert law["3_turn_records"][name][key]["same_exposure_arm_equals_native_arm_with_every_turn_inverted"] is True
    assert law["3_turn_records"][name][
        "ports_where_the_code_map_takes_the_turn_to_the_opposite_exposure_at_the_reflected_port"] == 12
    assert law["3_turn_records"][name][
        "ports_where_the_code_map_takes_the_turn_to_the_same_exposure_at_the_reflected_port"] == 0
    geometry = independent["D_turn_geometry"][str(g)]
    assert geometry["XK carries the registered pulse(p, +pi/6) to pulse(sigma(p), -pi/6) for all 12 ports"] is True
    assert geometry["... and to pulse(sigma(p), +pi/6) for some port"] is False
gaps["exact_tables_against_registered_reader"] = max(
    v["largest_absolute_difference"] for v in registered["a_exact_tables_against_registered_reader"].values())
named = law["3_named_turn_reading"]
n2 = second["named_turn_readings"]
n3 = independent["C_turn_records"][str(MIRRORS["mirror x"])]["double at A"]["named_turn_B_port_1_A_Z_B_Y_P_equal_signs"]
triples = [(named["native_arm"]["float"], n2["exposure pi/6 at port 1: P(Z at A and Y at B equal), native arm"],
            n3["native"]),
           (named["mirror_arm"]["float"], n2["exposure -pi/6 at port 7: the same reading, mirror arm"],
            n3["mirror_arm"]),
           (named["same_exposure_arm"]["float"], n2["exposure pi/6 at port 7: the same reading, same-exposure arm"],
            n3["same_exposure_arm"])]
gaps["named_turn_reading_second_method"] = max(abs(x - y) for x, y, _ in triples)
gaps["named_turn_reading_independent_recomputation"] = max(abs(x - z) for x, _, z in triples)
out["turn_records"] = {
    "trials_with_a_difference_idle_single_turns_ordered_pairs": agreed,
    "computations_that_agree": ["first method, exact", "second method, Collider kernel",
                                "registered pulses and registered reader", "independent recomputation"],
    "named_reading_in_the_first_method_the_second_method_and_the_independent_recomputation": {
        "native_arm": list(triples[0]), "mirror_arm": list(triples[1]), "same_exposure_arm": list(triples[2])}}

# 5 controls
c1, c2, c3 = law["4_controls"], second["controls"], independent["F_weakened_arms_and_changed_laws"]
assert c1["C0_proper_half_turn_about_the_electric_axis"]["entries_that_differ"] == 0
assert max(registered["control_proper_half_turn_largest_difference"].values()) < 1e-12
for name, g in MIRRORS.items():
    for key in PREPARATIONS:
        assert all(v["trials_with_a_difference_of_157"] == 0 for v in c1["C1_dwell_pi"][name][key].values())
    assert all(v["entries_that_differ"] == 0 for arm in ARMS for v in c2["dwell_pi"][name][arm].values())
    assert c3[str(g)]["dwell_pi_mirror_arm"]["trials_with_a_difference_of_157"] == 0
    assert c3[str(g)]["dwell_pi_same_exposure_arm"]["trials_with_a_difference_of_157"] == 0
    weak = c1["weakened_mirror_arms_double_at_A"][name]
    assert weak["weak_axes_left_unreflected"] == c3[str(g)]["mirror_arm_with_weak_axes_left_unreflected"]
    assert weak["ports_1_and_2_exchanged_after_the_reflection"] == c3[str(g)][
        "mirror_arm_with_ports_1_and_2_exchanged_after_the_reflection"]
    assert weak["weak_axes_left_unreflected"]["trials_with_a_difference_of_157"] > 0
    assert weak["ports_1_and_2_exchanged_after_the_reflection"]["trials_with_a_difference_of_157"] > 0
    changed = c1["C3_changed_laws"]
    assert changed["exchanged_frames"][name]["mirror_arm"] == c3[str(g)]["exchanged_frames_mirror_arm"]
    assert changed["exchanged_frames"][name]["same_exposure_arm"] == c3[str(g)]["exchanged_frames_same_exposure_arm"]
    assert changed["conjugate_projectors"][name]["mirror_arm"] == c3[str(g)]["conjugate_projectors_mirror_arm"]
for label in ("chi = pi/6", "chi = pi/2"):
    f, s = c1["C2_planted_phase"][label], c2["planted_phase"][label]
    assert f["sharp"]["entries_that_differ"] == 0 and s["sharp largest_native_minus_mirror"] < 1e-12
    assert f["matter"]["entries_that_differ"] == 0 and f["connected"]["entries_that_differ"] > 0
    assert abs(f["connected"]["largest_difference"] - s["connected largest_native_minus_mirror"]) < 1e-12
    gaps[f"planted phase {label}"] = max(abs(f["named"]["native_float"] - s["named_native"]),
                                         abs(f["named"]["mirror_float"] - s["named_mirror"]))
f, s = c1["C2_planted_twist_about_mouth_axis_pi_over_6"], c2["planted_twist"]
assert f["same_sense_in_both_arms"]["sharp"]["entries_that_differ"] > 0
assert all(f["twist_of_the_mirror_arm_reflected"][mode]["entries_that_differ"] == 0
           for mode in ("sharp", "matter", "connected"))
gaps["planted twist"] = max(
    abs(f["same_sense_in_both_arms"]["named"]["native_float"] - s["named_native"]),
    abs(f["same_sense_in_both_arms"]["named"]["mirror_float"] - s["named_mirror_same_sense"]),
    abs(f["twist_of_the_mirror_arm_reflected"]["named"]["mirror_float"] - s["named_mirror_twist_reflected"]))
f, s, e = c1["C3_changed_laws"], c2["changed_laws"], independent["E_faces_and_changed_laws"]
assert f["faces_of_the_cell"] == e["faces"] == 20
assert f["faces_with_the_same_orientation_in_the_two_frames"] == e[
    "faces_whose_triple_orientation_agrees_between_the_two_frames"]
signs = f["same_exposure_arm_mirror_x_signs_of_the_port_labelled_differences"]
for group in ("single turns", "ordered pairs"):
    for mine, theirs in (("exchanged_frames_against_registered", "exchanged frames against registered"),
                         ("conjugate_projectors_against_registered", "conjugate projectors against registered")):
        a, b = signs[group][mine], s[f"same-exposure arm, {group}, {theirs}"]
        assert all(a[k] == b[k] for k in ("reversed", "kept", "zero_in_both", "zero_in_one")), (group, mine)
for mine, theirs in (("exchanged_frames_against_registered", "exchanged_frames"),
                     ("conjugate_projectors_against_registered", "conjugate_projectors")):
    assert all(signs["single turns"][mine][k] == e[theirs][k] for k in ("reversed", "kept", "exact_negative"))
for label, theirs in (("exchanged_frames", "exchanged frames, mirror x"),
                      ("conjugate_projectors", "conjugate projectors, mirror x")):
    for arm in ARMS:
        assert f[label]["mirror x"][arm]["trials_with_a_difference_of_157"] == sum(
            v["trials_with_a_difference"] for v in s[theirs][arm].values())
        assert f[label]["mirror x"][arm]["entries_that_differ"] == sum(
            v["entries_that_differ"] for v in s[theirs][arm].values())
out["controls_agree"] = True
out["largest_float_gap_between_methods"] = gaps
assert max(gaps.values()) < 1e-12, gaps
C.write("compare-methods.json", out)
print(C.compact({k: v for k, v in out.items() if k != "inputs_sha256"}))
