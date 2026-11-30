"""Next decisions in the three dated Mamenas–Visser OpenWave preparations."""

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
        "product delivers positive energy to a matched receiver. The first sharp comparison "
        "erases stock order on both signs, and the parked field meter also returns work on bypass.",
        "Measure the loss of pair-formation or field energy on the release that delivers "
        "the neutral energy. A fresh confirmation needs an agreed task, public source "
        "and publication revisions, and an audit of the outgoing row and candidate pin.",
        ARCHIVE + "README.md#reproducing-the-first-result-from-the-public-evidence-checkout",
    ),
    SubmissionStep(
        4,
        "Particle stability",
        "The two readers found the hidden polarized port on all 60 tested panels. "
        "The theorem extends its persistence to every finite common word of the specified release.",
        "Select the mixed-input endpoint rule independently, or prove survival for every "
        "admissible rule. Freeze fresh releases and have blinded readers locate the excitation.",
        ARCHIVE + "2026-11-30-row-04-under-preparation/README.md",
    ),
    SubmissionStep(
        9,
        "Light neutral decay products",
        "On the selected decay source the collected excitation has zero excess charge "
        "and an upper bound of 0.05251 on transport inertia relative to the reference.",
        "Choose eligible sources independently of the lightness target, including heavy "
        "alternatives. Measure emission, charge and inertia on all eligible settings and retain refusals.",
        ARCHIVE + "2026-11-30-row-09-under-preparation/README.md",
    ),
)
