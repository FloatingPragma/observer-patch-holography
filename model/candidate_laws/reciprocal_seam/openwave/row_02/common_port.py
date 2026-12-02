"""Exact phase response of the two stocks before and after a strict v3 write.

Run from the RER checkout with
python -m model.candidate_laws.reciprocal_seam.openwave.row_02.common_port --verify
"""

import argparse
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.replay import (
    DOUBLE, LOADS, PORT_CHARGES, VACANT, WEAK_DOWN, WEAK_UP, charged_write,
)


def strict_components(left, right):
    """Keep the collar label throughout the write, then trace it for readout."""
    components = {}
    weak = (WEAK_UP, WEAK_DOWN)
    for (coin, contrast, first, second), amplitude in charged_write(left, right).items():
        if contrast != LOADS[left] - LOADS[right]:
            raise ValueError("Incorrect signed strict receipt")
        if PORT_CHARGES[first] + PORT_CHARGES[second] != PORT_CHARGES[left] + PORT_CHARGES[right]:
            raise ValueError("Strict write changed total code charge")
        vec = components.setdefault((coin, contrast), sp.zeros(4, 1))
        vec[2 * weak.index(first) + weak.index(second)] = amplitude
    if sum(vec.dot(vec) for vec in components.values()) != 1:
        raise ValueError("Strict write is unnormalized")
    return components


def pointer(overlap):
    # Start a path in |+>. The second path applies the declared port turn;
    # trace out stocks and collar, then read X and Y on separate copies.
    rho = sp.Matrix([[1, sp.conjugate(overlap)], [overlap, 1]]) / 2
    x_plus = sp.ones(2) / 2
    y_plus = sp.Matrix([[1, -sp.I], [sp.I, 1]]) / 2
    return {axis: str(sp.simplify(sp.trace(effect * rho)))
            for axis, effect in (("X_plus", x_plus), ("Y_plus", y_plus))}


def run():
    orientations = ((DOUBLE, VACANT), (VACANT, DOUBLE))
    turn = sp.Matrix(2, 2, sp.symbols("a b c d"))
    common = sp.kronecker_product(turn, turn)
    formations = {order: strict_components(*order) for order in orientations}
    for components in formations.values():
        for vec in components.values():
            residual = (common * vec - turn.det() * vec).applyfunc(sp.expand)
            if residual != sp.zeros(4, 1):
                raise ValueError("Common pulse distinguishes formation at this collar label")

    # In the eigenbasis of the registered rank-one weak port projector,
    # exp(-i theta Q) = diag(exp(-i theta), 1). A common basis change only
    # multiplies the antisymmetric two-stock vector by its determinant.
    pulse = (sp.sqrt(3) - sp.I) / 2
    panels = {}
    for setting, phase in (("idle", 1), ("positive", pulse), ("negative", sp.conjugate(pulse))):
        local = sp.diag(phase, 1)
        for route in ("both", "double_end_only"):
            for order, components in formations.items():
                left, right = [local if route == "both" or site == DOUBLE else sp.eye(2) for site in order]
                # Weak determinant at a double, identity at a vacancy.
                before = (left if order[0] == DOUBLE else right).det()
                joint = sp.kronecker_product(left, right)
                after = sum((vec.H * joint * vec)[0] for vec in components.values())
                expected = before if route == "both" else (1 + before) / 2
                if sp.simplify(after - expected) != 0:
                    raise ValueError("Strict-column overlap disagrees with the determinant or reduced half")
                row = {"double_and_vacancy": pointer(before), "formed_pair": pointer(after)}
                panel = panels.setdefault(setting, {})
                if route in panel and row != panel[route]:
                    raise ValueError("Reversing the orientation changed the pointer record")
                panel[route] = row
    if panels["positive"]["double_end_only"] != {
        "double_and_vacancy": {"X_plus": "sqrt(3)/4 + 1/2", "Y_plus": "1/4"},
        "formed_pair": {"X_plus": "sqrt(3)/8 + 3/4", "Y_plus": "3/8"},
    }:
        raise ValueError("Single-end positive control failed")
    return {
        "law": "Reciprocal Seam v3 material repair",
        "preparations": "The original sharp double and vacancy, and their strict write before a component-selecting measurement. Both orientations are tested.",
        "instrument": "Added coherent pointer, with an idle path and a driven path. Both stocks receive the same weak word in aligned frames in the common test. In the control, only the end originally occupied by the double is driven. The pointer leaves the collar untouched.",
        "source": "model/experiments/joined_seam/replay.py::charged_write",
        "port_action": "model/candidate_laws/reciprocal_seam/coupled/make_tables.py::pulse and the determinant lift in reciprocal_seam/SPEC.md",
        "common_word": "On each strict collar component (U tensor U) v = det(U) v for a symbolic two-by-two matrix U. The sharp input acquires det(U) from the double and 1 from the vacancy.",
        "collar_components_checked_by_orientation": {
            f"{LOADS[a]},{LOADS[b]}": len(components) for (a, b), components in formations.items()
        },
        "single_port_angles": {"idle": "0", "positive": "pi/6", "negative": "-pi/6"},
        "exact_pointer_probabilities": panels,
        "scope": "These are exact probabilities under supplied signed pulses. Both preparations have identical common-drive pointer statistics. No free evolution, elapsed-time calibration or rest energy enters the calculation.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        if result != json.loads(Path(__file__).with_name("common-port.json").read_text()):
            raise SystemExit("Common-port receipt differs")
        print("Common-port receipt verified")
    else:
        print(json.dumps(result, indent=2))
