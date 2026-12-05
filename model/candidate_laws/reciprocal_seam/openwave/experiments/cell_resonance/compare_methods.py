"""Compare the deciding numbers of resonance.py with the second methods (second_method.mjs, prony_check.py).

From the RER root, after the three scripts it compares:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/cell_resonance/compare_methods.py

Reads resonance.json, second-method.json and prony-check.json beside this file and writes compare-methods.json.
"""
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE / name).read_text())


def holds_object(value):
    return isinstance(value, dict) or (isinstance(value, list) and any(holds_object(item) for item in value))


def compact(value, indent=0):
    """JSON text: one line for a list that holds no object, for a short object and for a row of plain values."""
    flat = json.dumps(value)
    plain = isinstance(value, dict) and not any(isinstance(item, (dict, list)) for item in value.values())
    if not holds_object(value) or len(flat) + indent <= (360 if plain else 118):
        return flat
    pad = " " * (indent + 1)
    if isinstance(value, dict):
        rows = [f"{pad}{json.dumps(key)}: {compact(item, indent + 1)}" for key, item in value.items()]
        return "{\n" + ",\n".join(rows) + "\n" + " " * indent + "}"
    return "[\n" + ",\n".join(pad + compact(item, indent + 1) for item in value) + "\n" + " " * indent + "]"


def run():
    first, battery, owner = load("resonance.json"), load("second-method.json"), load("prony-check.json")
    out = {"release": first["release"], "seed": first["seed"],
           "inputs_sha256": {name: sha256((HERE / name).read_bytes()).hexdigest()
                             for name in ("resonance.json", "second-method.json", "prony-check.json")},
           "cells": {}}
    scan = "probability_of_a_gain_at_each_scan_point"
    for cell in ("complete_cell", "ports_1_and_2_disconnected"):
        a, b, o = first["readings"][cell], battery["cells"][cell], owner["cells"][cell]
        lines_a, lines_b = a["B"]["lines"], b["B"]["lines"]
        prony = [float(x) for x in o["lines"]]
        assert len(a["B"][scan]) == len(b["B"][scan]) == 361 and len(lines_a) == len(lines_b)
        assert len(a["O"]["click_probability"]) == len(b["O_click_probability_pulses_0_to_32"]) == 33
        out["cells"][cell] = {
            "B_scan_points_compared": len(a["B"][scan]),
            "B_scan_largest_difference_of_a_gain": max(abs(x - y) for x, y in zip(a["B"][scan], b["B"][scan])),
            "B_grid_lines_equal": [r["grid_line"] for r in lines_a] == [r["grid_line"] for r in lines_b],
            "B_grid_lines": [r["grid_line"] for r in lines_b],
            "B_refined_centres_largest_difference": max(abs(x["refined_centre"] - y["refined_centre"])
                                                        for x, y in zip(lines_a, lines_b)),
            "O_click_largest_difference_numpy_against_node": max(
                abs(x - y) for x, y in zip(a["O"]["click_probability"], b["O_click_probability_pulses_0_to_32"])),
            "O_click_largest_difference_numpy_against_60_digits": max(
                abs(x - float(y)) for x, y in zip(a["O"]["click_probability"], o["click_probability_pulses_0_to_32"])),
            "O_lines_equal_in_number": len(a["O"]["lines"]) == len(prony),
            "O_lines_largest_difference_fit_against_prony": max(abs(x - y) for x, y in zip(a["O"]["lines"], prony)),
            "O_lines_prony_distance_to_closed_forms": o["largest_distance_to_the_closed_forms"]}
    # the rate ratio from the second methods alone: node centre of the line at 3 over the Prony line at 3
    lines_b = battery["cells"]["complete_cell"]["B"]["lines"]
    prony = [float(x) for x in owner["cells"]["complete_cell"]["lines"]]
    three_b = min(lines_b, key=lambda r: abs(r["grid_line"] - 3))
    three_o = min(prony, key=lambda w: abs(w - 3))
    ratio = three_b["refined_centre"] / three_o
    held = [(r, min((w for w in prony if w != three_o), key=lambda w: abs(ratio * w - r["grid_line"])))
            for r in lines_b if r is not three_b]
    out["rate_ratio_from_second_methods"] = {
        "from_refined_centre": ratio, "from_grid_line": three_b["grid_line"] / three_o,
        "from_refined_centre_in_resonance_py": first["rate_ratio"]["fixed_on_the_line_at_3"]["from_refined_centre"],
        "held_out_largest_grid_deviation": max(abs(r["grid_line"] - ratio * w) for r, w in held),
        "held_out_largest_refined_deviation": max(abs(r["refined_centre"] - ratio * w) for r, w in held),
        "refined_centre_over_O_line": [
            {"O_line": w, "B_refined_centre": r["refined_centre"], "ratio": r["refined_centre"] / w}
            for r, w in sorted(held + [(three_b, three_o)], key=lambda item: item[1])]}
    # W's population constants recomputed in plain floating point from the closed forms
    levels = [0.0, (5 - sqrt(5)) / 2, 3.0, (5 + sqrt(5)) / 2]
    weights = [1 / 12, 1 / 4, 5 / 12, 1 / 4]
    mine = sorted(log(weights[i] / weights[j]) / (levels[j] - levels[i]) for i in range(4) for j in range(i + 1, 4))
    theirs = sorted(r["log_ratio_over_line"] for r in
                    first["W_mode_populations"]["stationary_populations_of_the_port_zero_load"]["rows"])
    out["W_population_constants"] = {"recomputed": mine,
                                     "largest_difference": max(abs(a - b) for a, b in zip(mine, theirs))}
    out["withdrawn_release_exposures"] = {
        "fit_lines_of_resonance_py": first["withdrawn_release_exposures"]["cells"]["complete_cell"]["lines_of_the_fit"],
        "the_same_list_at_60_digits_largest_residual": owner["withdrawn_release_exposures"]["alternative_list_largest_residual"],
        "largest_difference_of_the_two_lists": max(abs(a - float(b)) for a, b in zip(
            first["withdrawn_release_exposures"]["cells"]["complete_cell"]["lines_of_the_fit"],
            sorted(owner["withdrawn_release_exposures"]["alternative_list"], key=float)))}
    return out


if __name__ == "__main__":
    result = run()
    (HERE / "compare-methods.json").write_text(compact(result) + "\n")
    print(compact(result))
