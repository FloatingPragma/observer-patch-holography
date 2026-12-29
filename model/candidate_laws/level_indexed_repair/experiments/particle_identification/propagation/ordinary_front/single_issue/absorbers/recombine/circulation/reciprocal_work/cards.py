"""Rebuild the three Collider frames after verifying the paid records."""

import json
from pathlib import Path

from read import verify


def frame(label, substrate, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[{"label": k, "value": str(v)} for k, v in values],
        evidence="README.md",
    )


def deck():
    m, cleared = verify()
    total = [v + w for v, w in zip(m[0], m[1])]
    return dict(
        id="reciprocal-loop-work",
        rows=["OW-05"],
        title="What survives a reversed circuit?",
        preparation="Give one surplus unit to a six-station circuit starting at observer 1631. Reverse its route, or let it escape directly to the same catcher.",
        scope="Local sellers measure the grants needed to buy jobs at their doors. The experiment tests whether opposite currents leave opposite work readings after they stop.",
        frames=[
            frame(
                "Exchange source and pickup",
                "Give a grant to one face. Prepare each station’s first door, then let the unit travel freely for one lap.",
                "Six sellers around each pickup compare the grants needed to pay two named neighbours. Swapping which face serves as source gives the same change.",
                "Each seller uses its own paid jobs. The source’s first return closes the lap.",
                "The change reverses with the current on all seven faces. Disjoint faces give zero.",
                [
                    ("Ordered comparisons", len(m) ** 2),
                    ("Central pickup", m[0][0]),
                    ("Each neighbour", m[0][1]),
                ],
            ),
            frame(
                "Skip the shared edge",
                "Send one grant around the outside of two adjoining faces. Its ten payments leave their common edge untouched.",
                "The two enclosed faces each record the sum predicted from their separate calibrations. A six-payment outward-and-return flight changes no pickup.",
                "The launching station ends the test at its first return.",
                "The held flight tests the addition of two measured loop responses.",
                [
                    ("Enclosed face 1", total[0]),
                    ("Enclosed face 2", total[1]),
                    ("Neighbour shared by both", total[2]),
                ],
            ),
            frame(
                "Let the unit reach the catcher",
                "Leave a vacancy at 1628. After each first return, allow the same free service to continue until the unit clears.",
                "The positive circuit pays 1628 next. The reversed circuit takes a second, opposite lap first. Catcher 1628 receives the same ticket on both trials.",
                "Observer 1631 records one return in the first trial and two in the second. Both finish on 1628’s first receipt.",
                "Only the positive circuit retains its work signal after direct escape is subtracted. A resting magnetic moment remains unestablished.",
                [
                    ("Positive central reading", cleared["settle+"][0]),
                    ("Reversed central reading", cleared["settle-"][0]),
                    ("Payments to clearance", "7 / 13"),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    Path(__file__).with_name("replay.json").write_text(
        json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    )
