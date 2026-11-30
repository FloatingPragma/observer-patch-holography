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

TESTS = (
    "https://github.com/FloatingPragma/observer-patch-holography/blob/"
    "053a94d253d1929737a05f9bb621f86d7e352359/model/candidate_laws/mamenas_visser/openwave/"
)


SUBMISSION_ROUTE = (
    SubmissionStep(
        8,
        "Antimatter and annihilation",
        "On the retained preparation, opposite source charges disappear and the same neutral "
        "product delivers positive energy to a matched receiver. The package and hosted "
        "demonstration have been replayed.",
        "Measure defect formation or field energy and its loss into the neutral mode. "
        "Both hot input classes supply the orbital energy seen by the fixed receiver.",
        TESTS + "row_08/fixed_receiver/README.md",
    ),
    SubmissionStep(
        4,
        "Particle stability",
        "The two readers found the hidden polarized port on all 60 tested panels. "
        "The theorem extends its persistence to every finite common word of the specified release.",
        "The original repair calibration covers the first five active contacts of a tracial hole. "
        "Establish the independent basis of the recurrent pair service before filing.",
        TESTS + "row_04/number_closure/README.md#a-stability-test-from-the-original-mismatch-repair-experiment",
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
