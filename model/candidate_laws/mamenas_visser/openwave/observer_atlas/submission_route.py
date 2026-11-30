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
        "Opposite source charges disappear and a matched receiver records neutral transfer "
        "of preloaded orbital energy at the booked source seam. The local row assessment is Partial. "
        "A parked field meter records work with or without the collision.",
        "Measure a loss of pair-formation or field energy on the release that delivers "
        "the neutral excitation. Full-credit filing remains on hold.",
        "/sources/ow08_fixed_receiver",
    ),
    SubmissionStep(
        4,
        "Particle stability",
        "The two readers found the hidden polarized port on all 60 tested panels. "
        "The theorem extends its persistence to every finite common word of the specified release.",
        "The original repair calibration covers the first five active contacts of a tracial hole. "
        "Establish the independent basis of the recurrent pair service before filing.",
        "/sources/repair_fixed_points",
    ),
    SubmissionStep(
        9,
        "Light neutral decay products",
        "On the selected decay source the collected excitation has zero excess charge "
        "and an upper bound of 0.05251 on transport inertia relative to the reference. "
        "The finite eight-sign calculation gives three lighter settings. Seeded readouts retain heavy settings and refusals.",
        "Enroll parent transitions by an independent clock. Keep the donor and measure charge "
        "and two-lag flight on its daughter across all eligible settings.",
        ARCHIVE + "2026-11-30-row-09-under-preparation/README.md",
    ),
)
