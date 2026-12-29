"""Build the three emitter cards from the verified terminal ledgers."""

import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def value(name, n):
    return {"label": name, "value": str(n)}


def deck():
    results = runpy.run_path(str(HERE / "read.py"))["read"]()
    p, q = zip(*results["singles"], strict=True)
    return {
        "id": "emitter-work",
        "rows": ["OW-01", "OW-20"],
        "title": "Spend the work of a signed emitter",
        "preparation": "At the one-resident cut of emitter 32676884, either donor makes complete turns and funds the target. On matched copies release or hold its payment, then open a terminal for ordinary work.",
        "scope": "Two work comparisons identify the assayed source and distinguish where its work went. Electric charge and a force at the source require an independently calibrated drive before emission.",
        "frames": [
            {
                "label": "Spend a single payout at its destination",
                "substrate": "A, B or O can spend the actual extra unit in its own marked window. Calibrate each terminal on one and two additional pilot payments with T shuttered.",
                "observer": "A and O compare the extra tasks they paid after T was opened. Their difference reads the three prepared signs in order.",
                "clock": "Two receipts from each terminal’s own pilot bracket its issues through refusal.",
                "reading": "One work contrast reads the sign exactly, even if the other donor supplied the unit.",
                "values": [
                    value("A minus O for −, 0, +", ", ".join(map(str, p))),
                    value("Initial meter windows", results["counts"]["marked windows"]),
                ],
            },
            {
                "label": "Make the second comparison after emission",
                "substrate": "Use the same paid release and reference O. On another copy open B in place of A. No new choice reaches T before it pays.",
                "observer": "B minus O assigns different values to the same three sources. Subtract the neutral reading in each meter and test proportionality.",
                "clock": "The source issue precedes the choice of terminal and that terminal’s opening marker.",
                "reading": "One reference unit calibrates both gains. Two independently selectable work comparisons cannot both read one scalar property with constant gains.",
                "values": [
                    value("B minus O for −, 0, +", ", ".join(map(str, q))),
                    value("Neutral-subtracted determinant", results["minor"]),
                ],
            },
            {
                "label": "Predict the work after a full turn",
                "substrate": "Each third issue completes a turn. Test doses four, five and six against the forecast from one, two and three on the same preparation.",
                "observer": "On the three-unit and six-unit releases the three neighbours spend equal extras. Both signed differences vanish while every terminal gains work.",
                "clock": "T finishes its paid issues before the terminal window opens. The tests use the same reporter at each lead.",
                "reading": "Both contrasts repeat after three more payments. The two independent contrasts and the total recover the fractions of the three assayed preparations in a matched one-unit enrollment.",
                "values": [
                    value("Held meter windows", results["held"]["marked windows"]),
                    value("Recovered −, 0, + fractions", ", ".join(results["mixture"])),
                ],
            },
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    data = json.dumps(deck(), indent=2, ensure_ascii=False) + "\n"
    path = HERE / "replay.json"
    if args.record:
        path.write_text(data)
    assert path.read_text() == data
    print("Three emitter frames reproduced from terminal receipts.")
