"""Match the prepared current representations and test the 10M species hypotheses."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

from .boson_search.particle_family_readout import run as boson_test
from .lepton_search.particle_family_readout import run as lepton_test
from ...row_22.lean_10m_evidence.particle_family_readout import run as colour_test

HERE = Path(__file__).parent
ROOT = HERE.parents[5]
RESULT = HERE / "individual-family-assignments.json"


def reference_matches():
    """Compare measured representation signatures with the pre-breaking field dictionary."""
    standard = json.loads((ROOT / "code/defect_particle_classes/results.json").read_text())
    assert standard["all_checks_pass"]
    module = json.loads((HERE / "current-matter-readout.json").read_text())
    colour = {"1": (0, 0), "3": (Fraction(4, 3), 1), "3b": (Fraction(4, 3), -1), "8": (3, 0)}
    weak = {"1": 0, "2": Fraction(3, 4), "2b": Fraction(3, 4), "3": 2}
    angular = list(
        zip(
            module["colour_quadratic_casimir_by_block"],
            module["weak_quadratic_casimir_by_block"],
            module["relative_colour_centre_phase_in_turns_by_block"],
            strict=True,
        )
    )
    entries = []
    for i, (c, w, phase) in enumerate(angular):
        triality = int(3 * Fraction(phase))
        entries.append((f"material_branch_{i + 1}", 3, Fraction(c), w, triality))
    # The block-diagonal operator sectors commute with the central phase.
    for sector in module["operator_space_joint_casimir_dimensions"]:
        c, w = Fraction(sector["colour_casimir"]), sector["weak_casimir"]
        if c == Fraction(4, 3):
            # Cross-block maps and their adjoints have opposite centre phases.
            assert sector["dimension"] == 18
            entries.extend(
                (name, 9, c, w, sign) for name, sign in (("cross_block", 1), ("adjoint_cross_block", -1))
            )
        else:
            entries.append((f"operator_C{c}_W{w}", sector["dimension"], c, w, 0))
    result = {}
    for key, dim, c, w, triality in entries:
        # The first triplet has a nonzero central phase. Its scale and sign
        # relative to electroweak hypercharge have not been calibrated.
        neutral_central = key == "material_branch_2" or key.startswith("operator_")
        matches = [
            field["name"]
            for field in standard["fields"]
            if field["name"] not in {"nu_R", "anti-nu_R"}
            and colour[field["su3"]] == (c, triality)
            and weak[field["su2"]] == w
            and (not neutral_central or Fraction(field["Y"]) == 0)
        ]
        result[key] = {
            "dimension": dim,
            "colour_C2": str(c),
            "weak_C2": str(w),
            "triality": triality,
            "pre_breaking_gauge_labels_compatible": matches,
        }
    assert result["material_branch_1"]["pre_breaking_gauge_labels_compatible"] == ["u_R", "d_R"]
    assert result["material_branch_2"]["pre_breaking_gauge_labels_compatible"] == ["W"]
    assert result["operator_C3_W0"]["pre_breaking_gauge_labels_compatible"] == ["G"]
    return result


def run(topology, clicks):
    leptons = lepton_test(topology, clicks)
    colour = colour_test()
    bosons = boson_test()
    inventory = json.loads((ROOT / "model/evaluation/particles.json").read_text())["families"]
    tests = {
        "u": "marked constituent on one-mark reference",
        "c": "marked constituent on one-mark reference",
        "t": "marked constituent on one-mark reference",
        "d": "clear constituent on one-mark reference",
        "s": "clear constituent on one-mark reference",
        "b": "clear constituent on one-mark reference",
        "e": "terminal charged-orbital role",
        "mu": "middle charged-orbital role",
        "tau": "upper charged-orbital role",
        "nu-e": "neutral collector linked to electron",
        "nu-mu": "neutral collector linked to muon",
        "nu-tau": "neutral collector linked to tau",
        "gluon": "colour-adjoint current and transfer",
        "W": "opposite signed weak ladders",
        "Z": "massive neutral current and mixing",
        "photon": "transverse gapless neutral current",
        "H": "scalar matter or vector coupling and pole",
    }
    catalogue = {
        t[0]: {"target": t[1], "family": f["name"], "test": tests[t[0]]}
        for f in inventory
        for t in f["types"]
    }
    assert set(catalogue) == set(tests) and len(catalogue) == 17
    return {
        "targets": catalogue,
        "prepared_reference_matches": reference_matches(),
        "lepton_gateway_tests": leptons,
        "colour_link_tests": colour,
        "weak_and_neutral_tests": bosons,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", type=Path)
    parser.add_argument("sweep_one_clicks", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run(args.topology, args.sweep_one_clicks)
    if args.write:
        RESULT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    elif data != json.loads(RESULT.read_bytes()):
        raise ValueError("Individual family assignments differ from the deposited comparison")
    print(json.dumps(data, indent=2))
