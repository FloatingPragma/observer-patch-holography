"""Compare the two methods: the registered Python law against the Large Defect Collider.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/compare_methods.py

Reads material-terms.json, level1-census.json and interference.json (registered Python law) and
collider-check.json (Collider kernel, Collider field object, Level 1 sphere rebuilt from the seed). Run those
four scripts first. Checks: every material term of the two kernels on all 49 ordered stock pairs; the Collider's
withholding as the identity; the Level 1 wiring, strict seams with ranks, faces, route and face-free seam; and
every reading of the designs D1, D2, D3 on both carriers, the planted ladder included.
Writes compare-methods.json beside this file.
"""
import json
import os
import sys
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

import sympy as sp  # noqa: E402

from model.executable_model.carrier import CELL_SEAMS  # noqa: E402
from result_file import CARRIER, HERE, RELEASE, SEED, digest, write  # noqa: E402

FILES = ("material-terms.json", "level1-census.json", "interference.json", "collider-check.json")
part1, part2, part3, m2 = (json.loads((HERE / name).read_text()) for name in FILES)
TOL = 1e-12
checks = {"release": RELEASE, "seed": SEED,
          "inputs_sha256": {CARRIER: digest(ROOT / CARRIER), **{name: digest(HERE / name) for name in FILES}}}
assert all(data["release"] == RELEASE for data in (part1, part2, part3, m2)) and int(m2["seed"]) == SEED

# 0. the one shared input of the Collider script: the 30 seams of the registered cell
assert [tuple(e) for e in m2["cell_seams"]] == list(CELL_SEAMS)
checks["cell_seams_equal_registered_carrier"] = True

# 1. every material term of the two kernels
py = {}
for kind, l, r, nl, nr, amp, collar, shift in part1["terms_kind_left_right_new_left_new_right_amplitude_collar_shift"]:
    py.setdefault((kind, l, r), []).append((nl, nr, int(2 * F(amp)), tuple(collar) if collar else None, shift))
js = {}
for kind, l, r, nl, nr, halves, coin, collar, change in m2[
        "kernel_terms_operation_left_right_new_left_new_right_amplitude_halves_coin_collar_change"]:
    js.setdefault((kind, l, r), []).append((nl, nr, halves, (coin, collar) if coin is not None else None, change))
assert all(sorted(py[k]) == sorted(js[k]) for k in py), "kernels disagree on a material term"
assert set(py) == {k for k in js if k[0] != "withhold"}
assert all(v == [(k[1], k[2], 2, None, 0)] for k, v in js.items() if k[0] == "withhold")
checks["material_terms_equal"] = {"ordered_pairs": 49, "operations": ["repair", "exchange"],
                                  "terms": sum(map(len, py.values())),
                                  "withhold_is_the_identity_with_zero_change_on_all_49": True}

# 2. the Level 1 sphere rebuilt from the seed against the archived run
l1 = m2["level1"]
assert l1["owners"] == part2["run"]["owners"] and l1["enrolled_seams"] == part2["chart"]["enrolled_seams"]
assert l1["faces"] == part2["chart"]["faces"] and l1["smallest_route"] == part2["smallest_closed_route"]["owners"]
assert sorted(map(tuple, l1["strict_seams_with_rank"])) == [(1, 3, 36), (10, 11, 32), (25, 66, 8)]
assert l1["home_loads_on_route"] == part2["smallest_closed_route"]["home_loads"]
assert l1["face_free_seam"] == part3["declared_preparation_level1"]["face_free_seam_for_D3"]
checks["level1_wiring_equal"] = True


def num(text):
    """Exact text of the Python run as a float."""
    return float(sp.N(sp.sympify(text), 30))


compared = 0
largest = 0.0
for title, case in part3["cases"].items():
    other = m2["cases"][title]
    assert case["face_value_thirds_at_start"] == other["face_value_thirds_at_start"]
    for design, key in (("D1", "readings_opposite_X_and_quadrature"), ("D2", "readings_bright_and_quadrature"),
                        ("D3", "readings_bright_and_quadrature")):
        reg = case[design]["registers_that_distinguish_the_alternatives"]
        assert [reg["seams"], reg["faces"]] == other[design]["registers"], (title, design)
        for setting, readers in case[design][key].items():
            for reader in ("matter", "joint"):
                for a, b in zip(readers[reader], other[design]["readings"][setting][reader], strict=True):
                    largest = max(largest, abs(num(a) - b))
                    compared += 1
        for label, row in other[design].get("planted", {}).items():
            mine = case[design]["C1_planted_link_phase"][label]
            for a, b in zip(mine["joint"], row["joint"], strict=True):
                largest = max(largest, abs(float(a) - b))
                compared += 1
            for a, b in zip(mine["matter"], row["matter"], strict=True):
                largest = max(largest, abs(num(a) - b))
                compared += 1
            assert abs(row["joint"][0] - row["closed_form"][0]) < TOL
            assert abs(abs(row["joint"][1] - 0.5) - row["closed_form"][1]) < TOL
    if "seam_value_thirds_at_start" in other["D3"]:
        assert case["D3"]["seam_value_thirds_at_start"] == other["D3"]["seam_value_thirds_at_start"]
assert largest < TOL, largest
checks["readings_compared"] = compared
checks["largest_difference"] = largest
checks["engine_sha256"] = m2["engine"]["sha256"]
print(write("compare-methods.json", checks), end="")
