"""Register the recorded primary instrument with its specific booked clock."""

from model.executable_model.carrier import CELL_SEAMS

from . import NAME
from .base import hand
from .dynamics import release, seam_kraus, visit, write

__all__ = ["NAME", "release", "seam_kraus", "visit", "write"]

TITLE = "Reciprocal Seam"
ROLE = "main"
SUMMARY = (
    "The reciprocal seam law records both incoming loads and a fair placement on each odd total. "
    "A charged exchange changes the measured link. One pass can leave strict repairs available."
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
        "quantity": "multiplicities at material loads zero, one and two",
    },
    "exchange": {
        "value": {"contrast_coupling": 8, "isolated_contact_exposure": "pi"},
        "provenance": "designed",
        "quantity": "dimensionless seam coupling and exposure giving a whole-stock swap",
    },
    "initial_stock": {
        "value": (
            "sharp load 0 or 2 with probability 1/7 each; a five-level single "
            "stock with its held reference with probability 5/7"
        ),
        "provenance": "designed",
        "quantity": "registered material preparation",
    },
    "appointment": {
        "value": (
            "sealed distinct ballot words, 15/16 endpoint enrollment, one "
            "priority pass, exclusive sibling measurement only on admitted "
            "stocks"
        ),
        "provenance": "designed",
        "quantity": "finite primary and terminal scheduling rule",
    },
    "primary_record": {
        "value": "both incoming loads, one paired report per mutually enrolled gateway",
        "provenance": "designed",
        "quantity": "retained sharp comparison before each material write",
    },
    "tie_return": {
        "value": (
            "fresh independent fair bit and signed incoming contrast retained "
            "on the private seam"
        ),
        "provenance": "designed",
        "quantity": "placement on odd total load",
    },
    "work_supply": {
        "value": (
            "admit both arms with sufficient external work for positive changes"
            " of E²/18"
        ),
        "provenance": "designed",
        "quantity": "no price veto or copying of the internal level",
    },
    "electric_seam": {
        "value": (
            "oriented flux in thirds of e, with charge spectrum "
            "[0,1,1,1,0,-3,-3]; a conserving repair or full exchange shifts the"
            " same link by the charge entering its first observer"
        ),
        "provenance": "designed",
        "quantity": (
            "reciprocal endpoint flux, conserved divergence minus charge and "
            "independent sharp comparison cohort"
        ),
    },
    "versioned_observation": {
        "value": (
            "start with each owner’s first jointly read home load or isolated "
            "seal, append unseen readings from the previous local versions on "
            "enrolled gateways, select the lowest native slot for a duplicate, "
            "and seal after one empty update"
        ),
        "provenance": "designed",
        "quantity": "classical observer journal rule",
    },
    "coupled_current": {
        "value": "one common setting H_p = P_p - Q_p on the transported five-level stock",
        "provenance": "designed",
        "quantity": (
            "geometric port-to-stock coupling, with calibrated signed exposure "
            "and proper chart pulses"
        ),
    },
    "terminal_analyzers": {
        "value": (
            "24 held-code coordinates or two axes on the formed weak stock and "
            "its original partner, tracing over the electric links after the "
            "receiver-frame turn and return; independent clock and collar "
            "cohorts"
        ),
        "provenance": "designed",
        "quantity": "registered internal detector settings",
    },
    "settled_contacts": {
        "value": "vacancy and five singles on a finite tree with fixed exterior fluxes",
        "provenance": "designed",
        "quantity": "admitted tree releases on vacancies and singles only",
    },
    "free_schedule": {
        "value": "repeat disjoint layers of enrolled contacts in local priority order",
        "provenance": "designed",
        "quantity": "one layer per matched observer record",
    },
    "free_exchange": {
        "value": "pi/4",
        "provenance": "designed",
        "quantity": "coefficient of identity minus the flux-dressed swap per matched record",
    },
    "electric_phase": {
        "value": "1/108",
        "provenance": "designed",
        "quantity": (
            "coefficient of squared oriented flux per matched record, including"
            " spectator links"
        ),
    },
    "work_per_phase": {
        "value": 6,
        "provenance": "designed",
        "quantity": "conversion from phase to the common work units with electric cost E²/18",
    },
    "delivery_test": {
        "value": (
            "on separate preparations, check load after release and use the "
            "common booked receiver on arrival"
        ),
        "provenance": "designed",
        "quantity": (
            "held reference with an optional calibrated diagonal filter, "
            "retaining every refusal"
        ),
    },
}

CARRIER_SCOPE = {
    "native_cell": (
        "Each holder has twelve ports, thirty seams and three exterior gateways.",
        "SPEC.md#instruments",
    ),
    "hermitian": (
        "The booked one-stock generator is real symmetric. The primary comparison is a recorded channel.",
        "SPEC.md#cell",
    ),
    "locality": (
        "The booked generator couples adjacent ports. A release uses disjoint layers of enrolled contacts.",
        "SPEC.md#cell",
    ),
    "rotations": (
        "All sixty proper rotations preserve the booked hand. Fixed ballots select particular contacts.",
        "SPEC.md#cell",
    ),
    "rank_three_response": (
        "The booked generator has a triplet at the first gap. The independent unit-rate instrument and the ordered sweep have different responses.",
        "SPEC.md#cell",
    ),
    "federation": (
        "The booked generator covers one cell. The federation uses local appointments, with no single generator registered.",
        "SPEC.md#cell",
    ),
    "seam_cptp": (
        "All 300 directed checks use the 49 ordered inputs and trace out both load reports, the private seam and the outgoing field.",
        "SPEC.md#primary",
    ),
    "parameters": (
        "The price, work provision and clock exposures are declared settings. Physical units require calibration.",
        "candidate.py",
    ),
}

PREMISES = {}
JOINT = {}
PARTICLE_IDENTIFICATIONS = {}


def run(argv=None):
    from .runner import main

    return main(argv)
