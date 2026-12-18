"""Registration of the Phase Ledger Law candidate."""
from __future__ import annotations

from model.candidate_laws.reciprocal_seam_v5.base import hand
from model.executable_model.carrier import CELL_SEAMS

from . import NAME
from .law import CORNER_STEP_H, SEAM_ELECTRIC_DIVISOR, TIE_SUB_ANGLE, UNIFIED_GAUGE_G0, seam_kraus

__all__ = ["NAME", "seam_kraus", "run"]

TITLE = "Phase Ledger Law"
ROLE = "candidate"
SUMMARY = (
    "The Phase Ledger Law unifies multi-round sphere settling, versioned repair-event observer journals, "
    "coherent 2+1D Dirac and dual-corner Maxwell quantum field dynamics, 3+1D holographic bulk decoding, "
    "and intrinsic operational rulers and clocks inside one local repair rule on the complete three-contact "
    "echosahedral sphere, with no separate Phase-2 Hamiltonian, no Voronoi embedding, no added tangent "
    "spinor bundle, no spin connection, and no quenched seam punctures."
)
LABELLING = CELL_SEAMS
BOOKED_PROTOCOL = True
BOOKED_CELL = hand
PORT_DIMENSION = 49
CONTRAST_RANGE = (-2, 2)

PARAMETERS = {
    "exterior_carrier": {
        "value": "5-mode CAR exterior algebra on C^3 (+) C^2 (dim 32) per cell",
        "provenance": "designed",
        "quantity": "single fermionic local carrier on each echosahedral cell",
    },
    "primary_subspace": {
        "value": {"masks": [0, 1, 2, 4, 8, 16, 24], "multiplicities": [1, 5, 1]},
        "provenance": "derived",
        "quantity": "exact isometric low-load subspace Lambda^0 (+) Lambda^1 (+) Lambda^2(C^2) inside Lambda^*(C^5)",
    },
    "seam_participation": {
        "value": "all three exterior contacts per cell participate in strict settling, event logging, and coherent tie evolution",
        "provenance": "designed",
        "quantity": "complete trivalent contact sphere without quenched seam punctures",
    },
    "tie_cyclic_angle": {
        "value": {"theta_sub_rad": round(TIE_SUB_ANGLE, 12), "exact": "pi/24"},
        "provenance": "derived",
        "quantity": "unique coherent micro-step across 3 cyclic symmetric seam orderings (6 steps/round) fixing exact 50/50 fair stay/swap U_e(pi/4) on an isolated seam",
    },
    "seam_electric_cost": {
        "value": {"divisor": SEAM_ELECTRIC_DIVISOR, "formula": "E_s^2 / 108"},
        "provenance": "designed",
        "quantity": "local seam electric energy phase on charged exchanges in thirds of charge",
    },
    "dual_corner_step": {
        "value": {"h": round(CORNER_STEP_H, 12), "exact": "1/3"},
        "provenance": "designed",
        "quantity": "reversible dual-corner circulation step strictly inside the stability bound 0 < h < 2/3",
    },
    "unified_seam_coupling": {
        "value": {"g_0": UNIFIED_GAUGE_G0},
        "provenance": "designed",
        "quantity": "single dimensionless bare coupling on dual-corner plaquettes and seam electric cost, fixing e = sqrt(3/8) g_0",
    },
    "event_journal_rule": {
        "value": "versioned observer journals record round-r local repair outcomes and merge unseen (origin, round) entries from all three neighbours",
        "provenance": "designed",
        "quantity": "causally complete asynchronous repair-event history per observer",
    },
    "holographic_reader": {
        "value": "intrinsic two-way radar arrival times, vacuum correlation decay, and graph-harmonic bilinear response without external coordinates",
        "provenance": "designed",
        "quantity": "observer decoding of 3+1D bulk channels and intrinsic rulers from screen histories alone",
    },
}

CARRIER_SCOPE = {
    "native_cell": (
        "Each holder has twelve ports, thirty internal seams and three exterior gateways.",
        "SPEC.md#cell-and-exterior-carrier",
    ),
    "hermitian": (
        "The booked one-stock cell generator is Hermitian; coherent ties and dual-corner circulation act unitarily on settled states.",
        "SPEC.md#seam-write-and-coherent-ties",
    ),
    "locality": (
        "The booked cell generator couples adjacent ports; sphere writes act strictly across incident seams and 5- or 6-cell dual corners.",
        "SPEC.md#dual-corner-circulation-step",
    ),
    "rotations": (
        "All sixty proper rotations preserve the booked cell hand.",
        "SPEC.md#cell-and-exterior-carrier",
    ),
    "rank_three_response": (
        "The booked generator has a triplet at the first gap above the lowest level.",
        "SPEC.md#cell-and-exterior-carrier",
    ),
    "federation": (
        "One local write per gateway covers all 30, 120 and 480 gateways of the 20-, 80- and 320-cell spheres.",
        "SPEC.md#seam-write-and-coherent-ties",
    ),
    "seam_cptp": (
        "All 300 directed primary seam checks form complete Kraus families restricting the 1,024-dim coherent-tie exterior write to H_7 x H_7.",
        "SPEC.md#seam-write-and-coherent-ties",
    ),
    "parameters": (
        "All declared settings carry provenance and frozen values, with no rest scale, symmetry group or background geometry.",
        "candidate.py",
    ),
}

PREMISES = {}
JOINT = {}
PARTICLE_IDENTIFICATIONS = {}


def run(argv=None):
    from .evaluate_law import main

    return main(argv)
