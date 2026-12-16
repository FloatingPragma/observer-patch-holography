"""Register Reciprocal Seam v4 separately from the main candidate."""

from copy import deepcopy
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.candidate import PARAMETERS as PRIMARY
from model.executable_model.carrier import CELL_SEAMS

from . import booked_hand

NAME = "reciprocal_seam_v4"
TITLE = "Reciprocal Seam v4"
ROLE = "experimental"
SUMMARY = (
    "Keep the booked five-level port response. After repair, disjoint enrolled contacts "
    "can exchange settled stocks coherently with the reciprocal electric write."
)
LABELLING = CELL_SEAMS
# The inherited appointments and local updates form a protocol. There is no
# single one-excitation generator on the full cell for the common harness.
BOOKED_PROTOCOL = True
BOOKED_CELL = booked_hand

# The discrete channel acts on a pair of seven-label stocks. All five load
# contrasts occur in every matrix. Vary the incoming oriented electric reading
# over five integer values for the common channel check.
PORT_DIMENSION = 7 * 7
CONTRAST_RANGE = (-2, 2)


def seam_kraus(edge, contrast):
    from .foundations import seam_kraus as joint_channel

    return joint_channel(edge, contrast)


CARRIER_SCOPE = {
    "native_cell": (
        "The registered incidence has 20 triangular faces and degree five at each port.",
        "FOUNDATIONS.md#carrier",
    ),
    "hermitian": (
        "The booked one-stock clock has a real symmetric generator. Free releases have separate generators for each layer.",
        "FOUNDATIONS.md#clock",
    ),
    "locality": (
        "The booked clock couples only adjacent ports. A release changes stocks only across its active links.",
        "FOUNDATIONS.md#release",
    ),
    "rotations": (
        "All 60 proper rotations preserve the booked clock. An individual release schedule selects particular links.",
        "FOUNDATIONS.md#clock",
    ),
    "rank_three_response": (
        "The first gap of the booked clock is 1.381966 with multiplicity three. Primary binary loads stay fixed.",
        "FOUNDATIONS.md#binary",
    ),
    "federation": (
        "All three boards pass incidence checks. The clock is local and no single generator covers the federation protocol.",
        "FOUNDATIONS.md#carrier",
    ),
    "seam_cptp": (
        "All 300 primary channel checks pass on the joint 49-label input with unread collar and electric output.",
        "FOUNDATIONS.md#seams",
    ),
    "parameters": (
        "All 14 declarations pass the vocabulary and provenance screen. Physical calibration is separate.",
        "candidate.py",
    ),
}

PARAMETERS = {
    **deepcopy(PRIMARY),
    "settled_contacts": {
        "value": "vacancy and five singles on a finite tree with fixed exterior fluxes",
        "provenance": "designed",
        "quantity": "scope of the free service after primary repair",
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
        "quantity": "coefficient of squared oriented flux per matched record, including spectator links",
    },
    "work_per_phase": {
        "value": 6,
        "provenance": "designed",
        "quantity": "conversion from phase to the common work units with electric cost E²/18",
    },
    "delivery_test": {
        "value": "on separate preparations, check load after release and use the common booked receiver on arrival",
        "provenance": "designed",
        "quantity": "held reference with an optional calibrated diagonal filter, retaining every refusal",
    },
}

PREMISES = {
    "PR-01": {
        "status": "fulfilled",
        "note": (
            "On a fixed enrolled graph with fixed sealed home values the parent journal "
            "uses immutable versions. Free material comparisons do not overwrite the journal."
        ),
        "evidence": ["SPEC.md", "test_records.py", "../reciprocal_seam/engine.py"],
    },
    "PR-11": {
        "status": "fulfilled",
        "note": (
            "The one-cell classification uses the compact Lie inputs of the gauge paper. "
            "The exact booked generators also identify the traceless block algebra directly."
        ),
        "evidence": [
            "../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex",
            "charts.py",
            "CHARTS.md",
        ],
    },
}
HERE = Path(__file__).parent
JOINT = json.loads((HERE / "joint_assessments.json").read_bytes())
PARTICLE_IDENTIFICATIONS = json.loads((HERE / "particle_assessments.json").read_bytes())


def run(argv=None):
    from .runner import main

    return main(argv)
