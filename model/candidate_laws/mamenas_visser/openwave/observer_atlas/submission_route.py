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
        "On the retained preparation, opposite source charges disappear and the same neutral "
        "product delivers positive energy to a matched receiver. The package and hosted "
        "demonstration have been replayed.",
        "Resolve the draft’s direct links to its exact source and publication revisions, "
        "settle the task and timing with OpenWave, then audit the outgoing row and candidate pin.",
        ARCHIVE + "README.md#reproducing-the-first-result-from-the-public-evidence-checkout",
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
        "Select the mixed-input endpoint rule independently, or prove survival for every "
        "admissible rule. Freeze fresh releases and have blinded readers locate the excitation.",
        ARCHIVE + "2026-11-30-row-04-under-preparation/README.md",
    ),
)
