"""Register the recorded primary instrument with its specific booked clock."""

from copy import deepcopy

from model.executable_model.carrier import CELL_SEAMS

from ..reciprocal_seam_v4 import booked_hand
from ..reciprocal_seam_v4.candidate import PARAMETERS as INHERITED
from . import NAME
from .dynamics import release, seam_kraus, visit, write

__all__ = ["NAME", "release", "seam_kraus", "visit", "write"]

TITLE = "Reciprocal Seam v5"
ROLE = "experimental"
SUMMARY = (
    "The lead research candidate records both incoming loads and a fair placement on each odd total. "
    "A charged exchange changes the measured link. One pass can leave strict repairs available."
)
LABELLING = CELL_SEAMS
BOOKED_PROTOCOL = True
BOOKED_CELL = booked_hand
PORT_DIMENSION = 49
CONTRAST_RANGE = (-2, 2)

PARAMETERS = {
    **deepcopy(INHERITED),
    "primary_record": {
        "value": "both incoming loads, one paired report per mutually enrolled gateway",
        "provenance": "designed",
        "quantity": "retained sharp comparison before each material write",
    },
    "tie_return": {
        "value": "fresh independent fair bit and signed incoming contrast retained on the private seam",
        "provenance": "designed",
        "quantity": "placement on odd total load",
    },
    "work_supply": {
        "value": "admit both arms with sufficient external work for positive changes of E²/18",
        "provenance": "designed",
        "quantity": "no price veto or copying of the internal level",
    },
}
PARAMETERS["settled_contacts"]["quantity"] = (
    "admitted tree releases on vacancies and singles only"
)
PARAMETERS["appointment"]["value"] = (
    "sealed distinct ballot words, 15/16 endpoint enrollment, one priority pass, "
    "exclusive sibling measurement only on admitted stocks"
)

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
