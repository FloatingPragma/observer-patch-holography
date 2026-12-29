"""Build the OW-08 collector work replay from verified local notebooks."""

import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
check = runpy.run_path(str(HERE / "read.py"))["check"]


def card(label, xs):
    return {"label": label, "value": ", ".join(map(str, xs))}


def deck():
    report = check()
    left = report["substitution"]
    return {
        "id": "radiation-work",
        "title": "What work reaches the collector?",
        "rows": ["OW-08"],
        "preparation": "Repeat the unmarked Level 202 free flights from one or two rails to the working entrances at 1301 and 1311. Fork the work assays at the original irreversible payments into collector 653.",
        "scope": "Named receivers price the lost work in grants and test its relation to the temporal power of the payment train. Identifying photons and calibrating their energy on these modes remain open.",
        "frames": [
            {
                "label": "Calibrate both working neighbours",
                "substrate": "Give the entrance zero through four known deposits. From the drain-facing setting, permit up to six payments and vary the challenge grant.",
                "observer": "Each of the two working neighbours must receive twice from the entrance. Separate closing payers mark the end of both windows.",
                "clock": "Each witness counts actual payments from the entrance through its own closing receipt.",
                "reading": "Every added deposit saves one unit of challenge funding. The two witnesses give the same success threshold at either entrance.",
                "values": [
                    card("Added deposits", range(5)),
                    card("Least challenge grant", [6, 5, 4, 3, 2]),
                ],
            },
            {
                "label": "Test the price at disposal",
                "substrate": "Fork at the real debit. Following disposal, two funded working-side payments restore the counter's ready door. A three-unit compensated turn supplies the control.",
                "observer": "The two neighbours reprice their task. On every one-rail or two-rail disposal it now costs one unit more.",
                "clock": "The free flight fixes the cut on the entrance's own issue record. Alignment precedes either witness's challenge window.",
                "reading": "Each disposal removes one unit of available entrance work. The fully funded comparison turn preserves the original price.",
                "values": [
                    card(
                        "One-rail, two-rail disposals",
                        [
                            report["disposals"]["number"],
                            report["disposals"]["exchange"],
                        ],
                    ),
                    card(
                        "Price before, after, compensated",
                        report["priceBeforeAfterSham"],
                    ),
                ],
            },
            {
                "label": "Replace the distant sources",
                "substrate": "Two working neighbours alternately fund the counter. Repeat the sequence with the same donors, first paying after each deposit and then holding all four.",
                "observer": "Paying after each deposit reproduces the complete illuminated counter journal of each same-side one-rail double, including the original closing word.",
                "clock": "The two paid collector marks are dated on the receiver's own credits.",
                "reading": "The work loss stays at two. Bunching changes the temporal power of the payment train. A photon carrier frequency requires an independent reading.",
                "values": [
                    card(
                        "Disposal credits when paying after each",
                        left["1301/each"]["credits"],
                    ),
                    card(
                        "Credits with four held deposits", left["1301/batch"]["credits"]
                    ),
                    card(
                        "Squared even-minus-odd count",
                        [
                            left["1301/each"]["modulationPower"],
                            left["1301/batch"]["modulationPower"],
                        ],
                    ),
                ],
            },
            json.loads((HERE / "origin/card.json").read_bytes()),
        ],
    }


if __name__ == "__main__":
    rendered = json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(rendered)
    elif path.read_text() != rendered:
        raise SystemExit("The replay description differs from the verified readings.")
