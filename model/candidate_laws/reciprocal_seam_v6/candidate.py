"""Registration of the reciprocal seam v6 candidate law."""
from __future__ import annotations

from model.candidate_laws.reciprocal_seam_v5.base import hand
from model.candidate_laws.reciprocal_seam_v5.dynamics import seam_kraus
from model.executable_model.carrier import CELL_SEAMS

from . import NAME

__all__ = ["NAME", "seam_kraus", "run"]

TITLE = "Reciprocal Seam v6"
ROLE = "candidate"
SUMMARY = (
    "The reciprocal seam v6 candidate extends the echosahedral cell and five-mode exterior code with "
    "Spin(2) tangent-spinor transport across all three exterior contacts, repulsive load-evening Fock "
    "pairing, cyclic dual-face magnetic plaquettes, oriented three-gateway Trotter steps, and "
    "unfiltered normal-translation decoding."
)
LABELLING = CELL_SEAMS
BOOKED_PROTOCOL = True
BOOKED_CELL = hand
PORT_DIMENSION = 49
CONTRAST_RANGE = (-2, 2)

PARAMETERS = {
    "port_register": {
        "value": [1, 5, 1],
        "provenance": "designed",
        "quantity": "primary seam register multiplicities at material loads zero, one and two",
    },
    "exterior_code": {
        "value": "5-mode CAR exterior algebra on C^3 (+) C^2 paired with a two-component tangent spinor",
        "provenance": "designed",
        "quantity": "local fermionic carrier per echosahedral cell",
    },
    "seam_participation": {
        "value": "all three exterior contacts per cell participate in coherent transport",
        "provenance": "designed",
        "quantity": "complete trivalent contact graph without quenched seam punctures",
    },
    "spin_transport": {
        "value": "SU(2) geodesic parallel transport Omega_ij in Spin(2) on the Voronoi circumcenter dual",
        "provenance": "designed",
        "quantity": "tangent-frame alignment across every exterior seam",
    },
    "wilson_disagreement": {
        "value": {"r": 1.0},
        "provenance": "designed",
        "quantity": "dimensionless coefficient of the quadratic spinor seam-disagreement term",
    },
    "load_evening": {
        "value": {"mu_0": "dimensionless on-site penalty above critical coupling kappa_c ~ 1.07"},
        "provenance": "designed",
        "quantity": "repulsive quadratic load-evening coefficient on each cell occupancy",
    },
    "electric_seam": {
        "value": {"kappa_E": "dimensionless squared oriented seam-flux coefficient"},
        "provenance": "designed",
        "quantity": "electric flux energy per exterior seam under local charge balance",
    },
    "dual_plaquette": {
        "value": {"beta": "dimensionless dual-face cosine holonomy coefficient on 5- and 6-cell rings"},
        "provenance": "designed",
        "quantity": "magnetic loop coupling around every closed dual corner face",
    },
    "gateway_order": {
        "value": "oriented cyclic three-gateway Trotter order (0 -> 1 -> 2) with equal step tau",
        "provenance": "designed",
        "quantity": "local time-ordered gateway repair step on the twelve-port cell",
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
        "The booked one-stock cell generator is real symmetric; the curved-sphere Dirac repair Hamiltonian is Hermitian.",
        "SPEC.md#spinor-transport",
    ),
    "locality": (
        "The booked cell generator couples adjacent ports; sphere repair acts strictly across shared exterior seams and dual rings.",
        "SPEC.md#cyclic-plaquettes",
    ),
    "rotations": (
        "All sixty proper rotations preserve the booked cell hand.",
        "SPEC.md#cell",
    ),
    "rank_three_response": (
        "The booked generator has a triplet at the first gap, which splits into three rates under oriented cyclic gateway order.",
        "SPEC.md#gateway-schedule",
    ),
    "federation": (
        "One local write per gateway covers all 30, 120 and 480 gateways of the 20-, 80- and 320-cell spheres.",
        "SPEC.md#instruments",
    ),
    "seam_cptp": (
        "All 300 directed primary seam checks form complete Kraus families on the 49 ordered inputs.",
        "SPEC.md#primary",
    ),
    "parameters": (
        "All declared settings carry provenance and declare no rest scale, symmetry group or background geometry.",
        "candidate.py",
    ),
}

PREMISES = {}
JOINT = {}
PARTICLE_IDENTIFICATIONS = {}


def run(argv=None):
    from .evaluate_law import main

    return main(argv)
