"""Registration of the reciprocal seam v6 candidate law."""
from __future__ import annotations

from model.candidate_laws.reciprocal_seam_v5.base import hand
from model.executable_model.carrier import CELL_SEAMS

from . import NAME
from .dynamics import GAUGE_G0, LOAD_MU0, MOUTH_LAMBDA_CYC, WILSON_R, seam_kraus

__all__ = ["NAME", "seam_kraus", "run"]

TITLE = "Reciprocal Seam v6"
ROLE = "candidate"
SUMMARY = (
    "The reciprocal seam v6 candidate unifies sphere settling and settled-screen quantum repair on one "
    "five-mode CAR exterior carrier paired with a curved-sphere Spin(2) tangent spinor: complete "
    "three-contact settling under a fair CAR seam write, one static symmetric repair Hamiltonian with "
    "frozen couplings (r = 1, mu_0 = 1.25, g_0 = 1, lambda_cyc = 1), and unfiltered per-observer "
    "normal-translation decoding."
)
LABELLING = CELL_SEAMS
BOOKED_PROTOCOL = True
BOOKED_CELL = hand
PORT_DIMENSION = 49
CONTRAST_RANGE = (-2, 2)

PARAMETERS = {
    "exterior_carrier": {
        "value": "5-mode CAR exterior algebra on C^3 (+) C^2 (dim 32) paired with a 2-component tangent spinor",
        "provenance": "designed",
        "quantity": "single fermionic local carrier per echosahedral cell",
    },
    "primary_subspace": {
        "value": {"masks": [0, 1, 2, 4, 8, 16, 24], "multiplicities": [1, 5, 1]},
        "provenance": "derived",
        "quantity": "exact isometric low-load subspace Lambda^0 (+) Lambda^1 (+) Lambda^2(C^2) inside Lambda^*(C^5)",
    },
    "seam_participation": {
        "value": "all three exterior contacts per cell participate in settling and coherent transport",
        "provenance": "designed",
        "quantity": "complete trivalent contact sphere without quenched seam punctures",
    },
    "spin_transport": {
        "value": "SU(2) geodesic parallel transport Omega_ij in Spin(2) on the Voronoi circumcenter dual",
        "provenance": "designed",
        "quantity": "tangent-frame alignment across every exterior seam",
    },
    "wilson_disagreement": {
        "value": {"r": WILSON_R},
        "provenance": "designed",
        "quantity": "dimensionless coefficient of the quadratic spinor seam-disagreement term",
    },
    "load_evening": {
        "value": {"mu_0": LOAD_MU0},
        "provenance": "designed",
        "quantity": "repulsive quadratic load-evening weight matching the integer settling unevenness functional",
    },
    "seam_flux_coupling": {
        "value": {"g_0": GAUGE_G0},
        "provenance": "designed",
        "quantity": "single unified dimensionless seam-flux and dual-face plaquette coupling",
    },
    "mouth_orientation_commutator": {
        "value": {"lambda_cyc": MOUTH_LAMBDA_CYC},
        "provenance": "designed",
        "quantity": "static Hermitian cyclic mouth-commutator weight on the cell-internal G/4 tilt band",
    },
    "coupled_current": {
        "value": "H_p = P_p - Q_p on the five-level port service",
        "provenance": "designed",
        "quantity": "geometric port-to-stock generators inherited from the booked cell algebra",
    },
    "holographic_reader": {
        "value": "unfiltered finite-patch normal-translation decoding of conserved bilinear and composite channels",
        "provenance": "designed",
        "quantity": "observer decoding from surface two-point and three-point records without cubic phase filtering",
    },
}

CARRIER_SCOPE = {
    "native_cell": (
        "Each holder has twelve ports, thirty internal seams and three exterior gateways.",
        "SPEC.md#instruments",
    ),
    "hermitian": (
        "The booked one-stock cell generator, the static mouth operator, and the curved-sphere repair Hamiltonian are Hermitian.",
        "SPEC.md#settled-screen-hamiltonian",
    ),
    "locality": (
        "The booked cell generator couples adjacent ports; sphere settling and coherent repair act strictly across incident seams and dual rings.",
        "SPEC.md#settled-screen-hamiltonian",
    ),
    "rotations": (
        "All sixty proper rotations preserve the booked cell hand.",
        "SPEC.md#cell",
    ),
    "rank_three_response": (
        "The booked generator has a triplet at the first gap, which splits into three rates under the static oriented mouth operator.",
        "SPEC.md#static-mouth-operator",
    ),
    "federation": (
        "One local write per gateway covers all 30, 120 and 480 gateways of the 20-, 80- and 320-cell spheres.",
        "SPEC.md#settling-and-record-writing",
    ),
    "seam_cptp": (
        "All 300 directed primary seam checks form complete Kraus families obtained by restricting the full 1024-dim exterior write to H_7 x H_7.",
        "SPEC.md#settling-and-record-writing",
    ),
    "parameters": (
        "All declared settings carry provenance and frozen numeric values, with no rest scale, symmetry group or background geometry.",
        "candidate.py",
    ),
}

PREMISES = {}
JOINT = {}
PARTICLE_IDENTIFICATIONS = {}


def run(argv=None):
    from .evaluate_law import main

    return main(argv)
