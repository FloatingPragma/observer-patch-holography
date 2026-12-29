"""Build the three display frames from the independent receiver-book check."""

import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
check = runpy.run_path(str(HERE / "check.py"))["check"]


def deck():
    ordinary, reversed_panel, changed_stock = check()
    arms = ordinary["arms"]

    def display(xs):
        return ", ".join(map(str, xs))

    def value(label, xs):
        return {"label": label, "value": display(xs)}

    return {
        "id": "first-door",
        "title": "Which door paid first?",
        "rows": ["OW-03"],
        "preparation": "On the same complete Level 1 opening change only the first door at 2. Give the native sphere four units per working register and release it to clearance.",
        "scope": "Two late receipt identities recover the preparation. The early scalar amplitudes require additional signed reports and a memory rule. Physical phase and rest frequency remain open.",
        "frames": [
            {
                "label": "Compare two receipts far into the release",
                "substrate": "Each of the three starts sends money through the same three doors. The receiving words carry the same payload at the comparison.",
                "observer": "Observer 7 asks whether 2 paid. Observer 17 asks whether 22 paid. The answers identify the preparation even after reversing receiving priority.",
                "clock": "Compare credit 368 at 7 with credit 392 at 17. Each station counts its own arriving payments.",
                "reading": "Two yes answers identify door 0. Only 7 answering yes identifies door 1. Only 17 answering yes identifies door 2.",
                "values": [
                    value(
                        "Ordinary payers at (7, 17) for first doors 0, 1, 2",
                        ["/".join(map(str, r["latePayers"])) for r in arms],
                    ),
                    value(
                        "Payers after reversing priority",
                        [
                            "/".join(map(str, r["latePayers"]))
                            for r in reversed_panel["arms"]
                        ],
                    ),
                ],
            },
            {
                "label": "Predict the next payment",
                "substrate": "After clearance, admit one unit at 2 and enrol its first payment. Three neighbouring observers independently counted all its prior outputs.",
                "observer": "The initial door plus the count modulo three predicts the receiving station. Each partner checks the matching incoming word.",
                "clock": "At four units per register, observer 2 has accumulated 579 credits. At three units it has 389.",
                "reading": "The next receiver agrees with the original first door after 194 full turns. Reducing the opening stock rotates every answer forward by one door.",
                "values": [
                    value(
                        "Free payments from 2 at each stock",
                        [arms[0]["debitsAt2"], changed_stock["arms"][0]["debitsAt2"]],
                    ),
                    value(
                        "Query receivers at stock four",
                        [r["probeReceiver"] for r in arms],
                    ),
                    value(
                        "Query receivers at stock three",
                        [r["probeReceiver"] for r in changed_stock["arms"]],
                    ),
                ],
            },
            {
                "label": "Try to hear the early signed wave",
                "substrate": "Attach the experimental signed reports to the very same payments. Compare a relay that remembers its previous difference with one that overwrites it.",
                "observer": "The entire ordinary books of 0, 9, 7 and 17 still match across the three starts when the fourth signed report arrives.",
                "clock": "The fourth report from 0 reaches each neighbour at credit 10, or 12 under reversed priority. The earliest common ordinary prefix among these four books extends through 367 credits.",
                "reading": "The retained and overwritten amplitudes make distinct predictions on identical reference-law payments. A native phase-sensitive observation that chooses between them remains open.",
                "values": [
                    value(
                        "Fourth signed reports with memory",
                        [r["kept"][3] for r in arms],
                    ),
                    value(
                        "Fourth reports with overwrite",
                        [r["overwritten"][3] for r in arms],
                    ),
                    value(
                        "Minimum worst-case native-prefix error",
                        [ordinary["amplitudeRadius"]],
                    ),
                ],
            },
        ],
    }


if __name__ == "__main__":
    out = json.dumps(deck(), indent=2, ensure_ascii=False) + "\n"
    path = HERE / "replay.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(out)
    elif path.read_text() != out:
        raise SystemExit("Published cards differ from the verified native books")
