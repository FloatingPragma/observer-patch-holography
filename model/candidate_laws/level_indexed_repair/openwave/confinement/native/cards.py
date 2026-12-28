"""Package the checked separation readings for the Collider."""

import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def facts(*items):
    return [{"label": k, "value": str(v)} for k, v in items]


def deck():
    result = runpy.run_path(str(HERE / "read.py"))["check"]()
    assert result == json.loads((HERE / "readings.json").read_bytes())
    lengths = (1, 3, 6)
    work = [result["work"][f"{length}/None/0"] for length in lengths]
    held = [result["matched"]["cashiers"][str(length)] for length in lengths]

    def column(rows, field):
        return ", ".join(str(r[field]) for r in rows)

    def radii(mode):
        return ", ".join(
            str(result["thresholds"][f"{key}/{mode}"]["firstRadius"])
            for key in ("1/3", "3/6")
        )

    return {
        "id": "confinement",
        "rows": ["OW-22"],
        "title": "Does moving one deposit make its companion cost more?",
        "preparation": "Open the same Level 202 hub at 1841 with source 335, companion 1845, both or neither. Let the first branch clear to three catchers. Compare against a fixed appointment at every cashier.",
        "scope": "The observers resolve ordinary transport, a shared round trip and an apparent linear signal from independent flights. Separating work for identified colour sources in physical units remains open.",
        "frames": [
            {
                "label": "Cross the two source shutters",
                "substrate": "335 supplies the guide beyond 369. Independently open or close 1845, which enables the companion task from 1843 to 332. Repeat the four settings at each catcher.",
                "observer": "Observer 1841 and its neighbour 328 check a bilateral round trip. The guide and the companion’s witness count their own paid work.",
                "clock": "Match the side and ordinal of every receipt. Distinguish the release, continuation and final cashier windows on each observer’s own record.",
                "reading": "Take both-source work, subtract the two single-source runs and add the blank. One round trip disappears near the hub at every distance, even though the guide gains five real payments.",
                "values": facts(
                    ("Working separations", result["workingSeparations"]),
                    ("Joint guide payments", column(work, "jointGuideTickets")),
                    ("Connected total payments", column(work, "paidPairDifference")),
                ),
            },
            {
                "label": "Pay every cashier in the blank",
                "substrate": "Keep all five cashier appointments identical across all four settings. Fund 374, 380, 353, 1843 and 1895 after the release, even with both sources closed.",
                "observer": "At the three successive settings, witnesses 371, 357 and 304 watch for the payment from their chosen catcher.",
                "clock": "Record each witness’s incoming task payment after the release window. All source openings and preceding release words agree with the earlier experiment.",
                "reading": "The two farther witnesses get paid even in the blank. Pairing every guide ticket with the companion’s successful task produces a straight line. Multiplying readings from independent single-source runs gives the same line.",
                "values": facts(
                    ("Task payments in the blanks", column(held, "blankTaskPayments")),
                    (
                        "Selected witness paid in blank",
                        column(held, "blankAtSelectedWitness"),
                    ),
                    (
                        "Joint coincidence after single-source subtraction",
                        column(held, "connectedCrossSitePairs"),
                    ),
                    (
                        "Independent one-source product",
                        column(held, "independentGuideTimesCompanion"),
                    ),
                ),
            },
            {
                "label": "Check what the nearest observers can distinguish",
                "substrate": "Pool each home’s book with progressively more working neighbours. Count the signed occurrences of every complete book pattern over the eight crossed source and separation settings.",
                "observer": "At 369, compare 328’s release entries and 374’s later task payment. Repeat the exhaustive comparison around every centre that can see an active book.",
                "clock": "Each record preserves its local order, carried labels and assay windows. No synchronization between observers is used.",
                "reading": "The earlier paid records require radii two and three for the two separation changes. Revealing the cashier appointment, or funding all cashiers and letting the extra work reach their books, brings the first distinctions closer.",
                "values": facts(
                    ("Minimum pooled radii, earlier paid records", radii("paid")),
                    ("Minimum radii with the local appointment", radii("appointment")),
                    (
                        "Minimum paid radii, all five cashiers",
                        ", ".join(
                            str(result["matched"]["firstPaidRadius"][k])
                            for k in ("1/3", "3/6")
                        ),
                    ),
                    (
                        "One-neighbourhood coincidence at 369",
                        column(held, "oneHopCoincidence"),
                    ),
                ),
            },
        ],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    raw = json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print("Three confinement replay frames agree with the checked observer records.")
