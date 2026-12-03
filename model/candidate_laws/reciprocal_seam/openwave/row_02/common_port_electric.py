"""Read a controlled common weak port turn on the strict birth with its flux unread."""
import argparse
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from ...electric import DOUBLE, VACANT, repair_terms
from .common_port import pointer


def reduced_birth(left, right):
    sectors = {}
    for term in repair_terms(left, right):
        sector = sectors.setdefault((term.collar, term.flux), sp.zeros(4, 1))
        sector[(term.left - 4) * 2 + term.right - 4] += term.amplitude
    return sum((v * v.H for v in sectors.values()), sp.zeros(4))


def compare():
    born = sp.diag(0, sp.S.Half, sp.S.Half, 0)
    for left, right in ((DOUBLE, VACANT), (VACANT, DOUBLE)):
        if reduced_birth(left, right) != born:
            raise ValueError("Strict matter and link terms disagree in this orientation")
    a, b, c, d = sp.symbols("a b c d")
    symbolic = sp.Matrix([[a, b], [c, d]])
    joint = sp.kronecker_product(symbolic, symbolic)
    if sp.expand(sp.trace(born * joint) - symbolic.det()) != b*c:
        raise ValueError("Common turn pointer is inconsistent with the electric birth")
    if sp.simplify(sp.trace(born * sp.kronecker_product(symbolic, sp.eye(2))) - (a+d)/2):
        raise ValueError("Selective turn differs from the calibrated single-stock marginal")
    _, frame = oriented_cell_frames()
    groups = {}
    for port in range(12):
        w = frame[:, port]
        # For the projector (I + w.sigma/||w||)/2, the squared
        # off-diagonal entry is (1-w_z^2/||w||^2)/4.
        weight = sp.radsimp(sp.simplify((1-w[2]**2/w.dot(w))/4))
        groups.setdefault(weight, []).append(port)
    phase = (sp.sqrt(3) - sp.I) / 2
    readings = []
    for weight, ports in sorted(groups.items(), key=lambda item: float(item[0])):
        after = sp.expand(phase + (phase - 1)**2 * weight)
        positives = pointer(after)
        readings.append({"ports": ports, "charge_basis_projector_cross_weight": str(weight),
                         "positive_common_pointer_after": positives,
                         "positive_common_Y_plus": float(sp.sympify(positives["Y_plus"])),
                         "negative_common_pointer_after": pointer(sp.conjugate(after))})
    return {"release": "20261203-electric-seams-v1", "orientations_compared": 2,
            "instrument": "Extra coherent idle/driven pointer at the forming seam, driving matter alone and leaving the electric link untouched. The drive is an externally supplied instrument.",
            "common_symbolic_overlap_before": "det(U)", "common_symbolic_overlap_after": "U_00 U_11",
            "selective_symbolic_overlap_before": "det(U)", "selective_symbolic_overlap_after": "Tr(U)/2",
            "positive_common_pointer_before": pointer(phase),
            "positive_double_only_pointer_after": pointer((1+phase)/2),
            "idle_common_pointer_before_and_after": pointer(1),
            "native_weak_port_turns": readings}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    report = compare()
    if args.verify and report != json.loads(Path(__file__).with_name("common-port-electric.json").read_text()):
        raise ValueError("Common-turn electric control differs from its deposited reading")
    print(json.dumps(report, indent=2))
