"""Publication work and other Mamenas–Visser OpenWave preparations."""

from dataclasses import dataclass


@dataclass(frozen=True)
class SubmissionStep:
    row: int
    title: str
    established: str
    next_step: str
    source: str


ARCHIVE = (
    "https://github.com/FloatingPragma/observer-patch-holography/blob/"
    "29f59ca89f5f701ee1feae795ff6d163fb082f2f/openwave/"
)

SUBMISSION_ROUTE = (
    SubmissionStep(
        8,
        "Antimatter and annihilation",
        "Opposite source charges disappear and a matched receiver records neutral transfer "
        "of preloaded orbital energy at the booked source seam. The local row assessment is Partial. "
        "Each matched receiver gain balances a preloaded source loss. Cold defects can disappear without a rung change.",
        "Compare a field or work record written before or during impact on otherwise matched cold orders. "
        "Their first retained sign erases the ordering information from every later detector.",
        "/sources/ow08_fixed_receiver",
    ),
    SubmissionStep(
        9,
        "Light neutral decay products",
        "The pre-existing formation rule enrolls both sectors, and the joined observer records "
        "establish a light neutral release on the retained guide.",
        "Bind the new result to the exact source and protocol, confirm the task and timing, "
        "and independently audit the outgoing row and candidate pin.",
        "https://github.com/FloatingPragma/observer-patch-holography/blob/main/"
        "openwave/2026-11-30-row-09-under-preparation/README.md",
    ),
)

OTHER_PREPARATIONS = (
    SubmissionStep(
        4,
        "Particle stability",
        "The two readers found the hidden polarized port on all 60 tested panels. "
        "The theorem extends its persistence to every finite common word of the specified release.",
        "The original repair calibration covers the first five active contacts of a tracial hole. "
        "Establish the independent basis of the recurrent pair service before filing.",
        "/sources/repair_fixed_points",
    ),
)
