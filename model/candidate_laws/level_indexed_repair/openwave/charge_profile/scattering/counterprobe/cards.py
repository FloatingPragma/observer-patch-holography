"""Build the Collider replay from the cold-verified bilateral payment books."""

import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def values(*pairs):
    return [{"label": label, "value": str(value)} for label, value in pairs]


def deck():
    evidence = runpy.run_path(str(HERE / "read.py"))["check"]()
    assert json.loads((HERE / "readings.json").read_bytes()) == evidence
    signs = [evidence["targets"][s] for s in ("-1", "0", "1")]
    standard = [row["mixed"]["standard"] for row in signs]
    extra = [row["mixed"]["extraPilot"] for row in signs]
    order = signs[2]["orderControl"]
    trials = signs[2]["trials"]

    def four_returns(swing):
        return ", ".join(
            str(trials[f"{u}/{v}"]["standard"])
            for u in (swing, -swing)
            for v in (1, -1)
        )

    def column(rows, field):
        return ", ".join(row[field] for row in rows)

    return {
        "id": "counterprobe",
        "title": "Can reversing two drives identify electric charge?",
        "rows": ["OW-01", "OW-20"],
        "preparation": "On the complete Level 0 sphere, mount each independently calibrated one-unit resident at 8. Stations 7 and 25 each vary the number of ordinary payments to 8 around two. Each input prompts one outward payment from 8.",
        "scope": "Two reversed sources and three target signs give a charge-like timing contrast at one drive strength. A second strength tests that interpretation. Physical electric charge, static work and the calibrated Coulomb force remain open.",
        "frames": [
            {
                "label": "Reverse each source separately",
                "substrate": "Give 8 one or three payments from each source. Two fixed inputs from 5 complete the drive. Each incoming payment and ordinary outward payment leaves the one-unit resident at its next door.",
                "observer": "Observer 5 remotely reads target 8. Independent funded assays check the sign at emission and the resident after readout.",
                "clock": "Keep 5's clock funded throughout nine drive slots. Observer 0 marks the final timing window with a payment. Count subsequent credits at 5 through the unique receipt from 8.",
                "reading": "Take one quarter of the difference between the two same-direction and two opposite-direction returns. The contrast reverses with the target sign and vanishes on the neutral resident.",
                "values": values(
                    ("Opening credit at 5", evidence["markerCreditAt5"]),
                    ("Positive resident, returns for ++, +−, −+, −−", four_returns(1)),
                    (
                        "Contrasts for negative, neutral, positive",
                        column(standard, "unit"),
                    ),
                ),
            },
            {
                "label": "Double only station 7’s swing",
                "substrate": "Station 7 now pays either zero or four units to 8. Station 25 keeps its one-or-three settings. Use the same detector and pilot schedule.",
                "observer": "Observer 5 compares eight corner settings. Station 8 and its two sources confirm the drive counts independently.",
                "clock": "Every return uses 5’s own credit interval after its opening marker. Hold the doubled-swing books out of the initial comparison.",
                "reading": "An ordinary three-door cycle predicts the observed reversal. A response proportional to both unwrapped drive offsets would double. The two strengths distinguish these predictions on the signed residents.",
                "values": values(
                    ("Positive resident, doubled returns", four_returns(2)),
                    (
                        "Predicted if proportional to both drives",
                        column(standard, "bilinearPrediction"),
                    ),
                    ("Measured after doubling", column(standard, "doubled")),
                    (
                        "Recovered bilinear coefficients",
                        column(standard, "bilinearComponent"),
                    ),
                ),
            },
            {
                "label": "Change the clock and reverse the payment order",
                "substrate": "On a copy, pay 5 one extra pilot between the first and second return opportunities. In separate held arms, place 25’s bank before 7’s at the positive resident, keeping their original counts.",
                "observer": "Observer 5 times the return. Observer 8 counts each pair in which a receipt from 7 precedes one from 25.",
                "clock": "Reversing the source order preserves each entire final readout book. Observer 8’s local incoming order still records which bank paid first.",
                "reading": "One extra clock credit gives the neutral target a nonzero contrast. The two-strength comparison detects the true product in 8’s ordered-pair count and locates it in the opposite ordering after the swap.",
                "values": values(
                    (
                        "Extra-pilot contrasts for negative, neutral, positive",
                        column(extra, "unit"),
                    ),
                    (
                        "7-before-25 coefficient, 7 first / 25 first",
                        f"{order['7first']['7']['bilinearComponent']} / {order['25first']['7']['bilinearComponent']}",
                    ),
                    (
                        "25-before-7 coefficient, 7 first / 25 first",
                        f"{order['7first']['25']['bilinearComponent']} / {order['25first']['25']['bilinearComponent']}",
                    ),
                    (
                        "Clocked windows across both intake priorities",
                        evidence["returnReadings"],
                    ),
                ),
            },
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    options = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    raw = json.dumps(deck(), indent=2, ensure_ascii=False) + "\n"
    path = HERE / "replay.json"
    if options.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print("Three Collider frames agree with the payment books.")
