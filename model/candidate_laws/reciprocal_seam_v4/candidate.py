"""Register Reciprocal Seam v4 separately from the main candidate."""

from copy import deepcopy

from model.candidate_laws.reciprocal_seam.candidate import PARAMETERS as PRIMARY
from model.executable_model.carrier import CELL_SEAMS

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
JOINT = {}


def run(argv=None):
    from .runner import main

    return main(argv)
