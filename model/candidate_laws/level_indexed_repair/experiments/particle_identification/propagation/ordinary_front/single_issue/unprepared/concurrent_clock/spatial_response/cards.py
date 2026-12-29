"""Build the viewer's three plates from the paid spatial reader."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def build():
    counts = run_path(str(HERE / "read.py"))["audit"]()

    def val(label, n):
        return {"label": label, "value": str(n)}

    return {
        "id": "free-flight-spatial-response",
        "rows": ["OW-30"],
        "title": "Is the free flight’s trail a wavelength?",
        "preparation": "Follow the unassisted grant from 1582 to 3432. Calibrate three jobs at each of eighteen observers by the neighbour that actually receives their payment.",
        "scope": "The rank compares repeated paid inquiries at successive named enrollments. Contact distance has no physical length calibration here. An independently phase-sensitive matter-wave detector remains open.",
        "frames": [
            dict(
                label="Read the payees",
                substrate="Let the original grant travel freely. At each of its eighteen receipts take a separate diagnostic copy and buy the next job at every station.",
                observer="Each observer records its payee. Every payee confirms the ticket. Earlier stations pay a changed neighbour, while those ahead pay the original one.",
                clock="Enroll each panel on a specified receipt of the original flight. No cross-clock subtraction enters.",
                reading="Successive payments leave one new station with a changed answer.",
                values=[
                    val("Changed at the start", counts[0]),
                    val("After nine payments", counts[9]),
                    val("At the final receipt", counts[-1]),
                ],
            ),
            dict(
                label="Stop the flight",
                substrate="Leave a vacancy successively at each possible destination, then query all eighteen observers after the whole preparation settles.",
                observer="Every real stop reproduces the corresponding moving-flight answers. Withhold the grant at the same opening and the original answers remain.",
                clock="After the ninth stop, off-path donors advance two observer clocks by two actual receipts each.",
                reading="The earlier observers still keep their changed payees and the later ones keep the old answers after the pilot receipts.",
                values=[
                    val("Stops matching the natural panel", len(counts) - 1),
                    val("Changed after ninth stop and pilots", counts[9]),
                ],
            ),
            dict(
                label="Test one spatial mode",
                substrate="Compare adjacent panels across the enrollments, each read from its own prepared copy.",
                observer="Each difference changes just one distinct observer’s answer. These eighteen independent differences cannot come from one fixed spatial profile with the two specified detector responses.",
                clock="The calculation permits a different complex mode amplitude at every enrollment and arbitrary fixed detector phases.",
                reading="The data measure local payment memory. The single-mode fit fails even without choosing a wavelength or physical time standard.",
                values=[
                    val("Measured independent differences", len(counts) - 1),
                    val("Linear quadrature ceiling", 2),
                    val("Fixed-reference intensity ceiling", 3),
                ],
            ),
        ],
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Use assertions. --write refreshes the replay.")
    deck = build()
    dest = HERE / "replay.json"
    if sys.argv[1:]:
        dest.write_text(json.dumps(deck, ensure_ascii=False, indent=2) + "\n")
    assert json.loads(dest.read_text()) == deck
