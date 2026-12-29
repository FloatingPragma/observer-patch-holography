"""Rebuild the compact source-assignment cards from the published ordinary books."""

import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
check = runpy.run_path(str(HERE / "read.py"))["check"]


def reading(label, values):
    return {"label": label, "value": ", ".join(map(str, values))}


def deck():
    r = check()
    first = r["examples"]["primary/42/same/blank"]
    delayed = r["examples"]["held/2/apart"]
    return {
        "id": "rail-assignments",
        "title": "Which source paid this collector?",
        "rows": ["OW-08"],
        "preparation": "Two source stations each receive one unit. Let both pay at opening, release A after the first mixer receipt from B, or let B clear before admitting A. The same two working counters face absorber 653.",
        "scope": "The comparison identifies the source of a particular disposal when ordinary payment histories force it. Carrier frequency and radiation identity require independent measurements.",
        "frames": [
            {
                "label": "Read the two working entrances",
                "substrate": "The left opening-42 counter pays the absorber twice at the same local credits through all three timings.",
                "observer": "Both complete unmarked output books agree across timings on each primary opening. Their pooled words leave distinct source assignments possible.",
                "clock": "At 1301 use its own credits at its first and second absorber payment. The earlier source and mixer have their own clocks.",
                "reading": "Either source can own the first left payment when both begin together. After either delayed release the first one must be B and the second A.",
                "values": [
                    reading("1301 disposal credits", [p[2] for p in first["tickets"]]),
                    reading(
                        "Best output-only score for unique assignment",
                        [r["bestOutputOnly"]],
                    ),
                ],
            },
            {
                "label": "Ask where the funding met",
                "substrate": "A working observer keeps one resident. Two receipts before any issue leave both source surpluses available for its next payment.",
                "observer": "1676 and 1285 each report whether their first two entries were incoming. One positive report detects every ambiguity on this apparatus.",
                "clock": "1676 reaches credit two on the simultaneous releases. In the ambiguous delayed preparation, 1285 reaches credit two after the mixer already paid.",
                "reading": "Further delaying the second source until clearance fixes each assignment. Delaying it only until the mixer hears B sometimes leaves both routes possible.",
                "values": [
                    reading(
                        "Ambiguous out of 20, together / after mixer / after clearance",
                        [r["simultaneousAmbiguous"], r["afterMixerAmbiguous"], 0],
                    ),
                    reading(
                        "Held delayed opening 2, meeting station and credit",
                        delayed["firstMeeting"],
                    ),
                ],
            },
            {
                "label": "Follow both grants to disposal",
                "substrate": "Trace the matched outgoing and incoming words. A waiting unit can cross successive local entries only while sufficient unspent funding remains.",
                "observer": "All paying stations contribute their books. Two independent readers account for every grant and every retained unit along both compatible source paths.",
                "clock": "All assignments respect the stations' local order and the enrolled release cuts. No scheduler tick supplies the duration.",
                "reading": "The dated work can now be assigned to an individual source on every fully delayed run. A source-side optical measurement is still needed to associate it with a carrier frequency.",
                "values": [
                    reading("Single-input controls resolved", [r["singles"]]),
                    reading(
                        "Uniquely assigned fully delayed runs", [r["clearedFixed"]]
                    ),
                    reading(
                        "False links when empty stations retain imaginary funding",
                        [r["falseLinksFromEmptyRegisters"]],
                    ),
                ],
            },
        ],
    }


if __name__ == "__main__":
    raw = json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(raw)
    elif path.read_text() != raw:
        raise SystemExit(
            "The replay differs from the independently checked source assignments."
        )
