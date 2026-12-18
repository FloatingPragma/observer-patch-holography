"""Registration of the Cadence Law candidate."""
from __future__ import annotations

from model.candidate_laws.reciprocal_seam_v5.base import hand
from model.executable_model.carrier import CELL_SEAMS

from . import NAME
from .law import (
    COOLING_RATIO_ETA,
    CORNER_STEP_H,
    SEAM_ELECTRIC_DIVISOR,
    SEAM_FLAG_GAMMA,
    TIE_SUB_ANGLE,
    seam_kraus,
)

__all__ = ["NAME", "seam_kraus", "run"]

TITLE = "The Cadence Law"
ROLE = "candidate"
SUMMARY = (
    "The Cadence Law is a single-pipeline, finite-memory local repair law on complete three-contact "
    "echosahedral spheres. Move 1 settles unbalanced H_7 loads to zero strict seams across all legal "
    "schedules while displacing seam electric flux E_s -> E_s + Delta q_s and preserving exact "
    "SU(3) x SU(2) x U(1) / Z_6 gauge forcing. Move 2 executes reversible dual-corner beats (h = 1/3) "
    "interleaved with a sharp projective 1-qubit cooling seam gate (gamma = 1/3, eta = 1/2), keeping "
    "local register energy bounded forever (zero overflow flags) while each observer's recorded 1-bit "
    "seam clicks from uncorrelated thermal memory admit an effective 2+1D massless QFT description, "
    "shared causal-set consensus across observers, and a growing 3+1D holographic approximately "
    "de Sitter ball decoded strictly across an air gap from observer journals."
)
LABELLING = CELL_SEAMS
BOOKED_PROTOCOL = True
BOOKED_CELL = hand
PORT_DIMENSION = 49
CONTRAST_RANGE = (-2, 2)

PARAMETERS = {
    "exterior_carrier": {
        "value": "5-qubit CAR exterior algebra Lambda*(C^3 (+) C^2) (dim 32, H_7 low-load sector) per cell",
        "provenance": "designed",
        "quantity": "single fermionic local carrier on each 12-port icosahedral cell",
    },
    "corner_memory": {
        "value": "finite d-level projected canonical corner register at local combinatorial frequency omega_loc = sqrt(deg_f / A_f)",
        "provenance": "derived",
        "quantity": "strictly finite local quantum memory per dual corner with zero overflow flags and exact convergence at 3-4 qubits",
    },
    "tie_cyclic_angle": {
        "value": {"theta_sub_rad": round(TIE_SUB_ANGLE, 12), "exact": "pi/24"},
        "provenance": "derived",
        "quantity": "unique cyclic coherent tie micro-step (6 steps/round) giving exact 50/50 fair stay/swap U(pi/4)",
    },
    "seam_electric_cost": {
        "value": {"divisor": SEAM_ELECTRIC_DIVISOR, "formula": "E_s^2 / 108"},
        "provenance": "designed",
        "quantity": "local seam electric energy phase on charged exchanges in thirds of charge",
    },
    "dual_corner_step": {
        "value": {"h": round(CORNER_STEP_H, 12), "exact": "1/3"},
        "provenance": "designed",
        "quantity": "reversible dual-corner beat step inside the stability bound 0 < h < 2/3",
    },
    "cooling_seam_gate": {
        "value": {"gamma": "1/3", "eta": "1/2", "derived_kappa": "1/6"},
        "provenance": "designed",
        "quantity": "unified 1-qubit sharp projective cooling seam gate (gamma = h = 1/3, kappa = gamma^2 / (2 h) = 1/6) driving pure 1-bit binary backaction across all levels L0-L3, keeping local register energy bounded forever while certifying a 6-qubit/corner full-experiment transfer bound on L2",
    },
    "initial_corner_state": {
        "value": "uncorrelated local thermal MaxEnt product state (n_bar = 1, zero initial spatial correlations)",
        "provenance": "derived",
        "quantity": "Premise A3 maximum randomness at fixed local energy with zero hand-injected vacuum",
    },
    "observer_journal_airgap": {
        "value": "confluent asynchronous journals J_i(H) carrying local repairs and discrete clicks; Layer 2 decoder has zero simulator imports",
        "provenance": "designed",
        "quantity": "strictly blind observer decoding from recorded outcomes alone",
    },
}

CARRIER_SCOPE = {
    "native_cell": (
        "Each holder has twelve ports, thirty internal seams and three exterior gateways.",
        "SPEC.md#cell-and-finite-memory-carrier",
    ),
    "hermitian": (
        "The booked one-stock cell generator is Hermitian; coherent ties and dual-corner beats act unitarily.",
        "SPEC.md#two-move-local-law-and-cooling-seam-gate",
    ),
    "locality": (
        "The booked cell generator couples adjacent ports; sphere writes act strictly across incident seams and dual corners.",
        "SPEC.md#two-move-local-law-and-cooling-seam-gate",
    ),
    "rotations": (
        "All sixty proper rotations preserve the booked cell hand.",
        "SPEC.md#cell-and-finite-memory-carrier",
    ),
    "rank_three_response": (
        "The booked generator has a triplet at the first gap above the lowest level.",
        "SPEC.md#cell-and-finite-memory-carrier",
    ),
    "federation": (
        "One local write per gateway covers all 30, 120 and 480 gateways of the 20-, 80- and 320-cell spheres.",
        "../../evaluation/evaluate.py",
    ),
    "seam_cptp": (
        "All 300 directed primary seam checks form complete Kraus families restricting the 1,024-dim coherent-tie exterior write to H_7 x H_7.",
        "SPEC.md#two-move-local-law-and-cooling-seam-gate",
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
