"""Rebuild the four-observer conclusions and the player cards from delivered records."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import clock_bounds
import detector
from read_trains import survey


def report():
    trials = survey()
    return dict(
        clocks=clock_bounds.check(trials[1501, 10]["calls"]),
        routes=detector.discovery(trials),
        detector=detector.compare(trials),
    )


def card(label, substrate, observer, clock, reading, *values):
    return dict(label=label, substrate=substrate, observer=observer, clock=clock,
                reading=reading, values=[dict(label=k, value=str(v)) for k, v in values])


def replay(data):
    counts = data["clocks"]["complete"]
    changes = data["routes"]["changes"]
    results = data["detector"]["openings"]
    correct = sum(results[k]["correct"] for k in (1499, 1500, 1501))
    held = results[1502]
    tied = held["waitTies"]
    assert all(len(group) == 2 for group in tied)
    return dict(
        id="return-order",
        title="Can a clock correction turn these replies into ranges?",
        rows=["OW-27"],
        preparation="Level Indexed Repair v0.1. Four grants on a bounded Level 202 patch. "
                    "Each new question waits for the preceding answer.",
        scope="Paid signals with supplied passive readers. No independent proper time, "
              "light travel time or gravitational interpretation. The final law remains open.",
        frames=[
            card("Compare the return order",
                 "Carry twelve numbered channels on the same ordinary payments.",
                 "312, 444, 564 and 724 · opening 1501",
                 "Each caller dates the launch and the answer in its own book.",
                 "Four calls to 564 fit inside one to 312 at 724. Later two calls to 312 fit "
                 "inside one to 564. Correcting for the measured reply waits also fails a "
                 "separate twelve-call comparison.",
                 ("Complete per placement", sum(counts.values())),
                 ("Directed channels", len(counts))),
            card("Trace the first copy",
                 "Move the first grant from 0 to 3 while keeping the other three fixed.",
                 "312 to 564 · placements 10 and 11",
                 "Request 13 reaches 564 at credit 2042 in both placements.",
                 "The relays report a different route between 78 and 81. Eight legs "
                 "share the change. These copies carry one piece of evidence.",
                 ("Transfers on the two paths", f"{changes[0][3]} and {changes[0][4]}"),
                 ("Intervening receipts", f"{changes[0][5]} and {changes[0][6]}")),
            card("Read five answers",
                 "Each intermediate station updates two bits from its waiting credits. "
                 "The receiver returns the bits unchanged.",
                 "724 and caller 312 · openings 1499 to 1501",
                 "Requests 7, 8, 9, 11 and 13",
                 "The two books agree on which source was funded under a calibration "
                 "built from these same placements. Four late answers need extra funding.",
                 ("Correct in calibration", f"{correct} of 48"),
                 ("Added rounds for each late return", results[1500]["late"][0][1])),
            card("Change the opening",
                 "Repeat all sixteen placements with the decoding table fixed.",
                 "724 and caller 312 · opening 1502",
                 "Same requests, same local start rule",
                 "The table fails to transfer. Seven opposite-source pairs have identical "
                 "wait strings even across all thirteen requests.",
                 ("Correct", held["correct"]), ("Unknown", held["unknown"]),
                 ("Wrong", 16 - held["correct"] - held["unknown"]),
                 ("Ceiling from all waits", f"{16-len(tied)} of 16")),
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    data = report()
    for name, value in (("readings", data), ("replay", replay(data))):
        text = json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
        path = HERE / f"{name}.json"
        if args.record:
            path.write_text(text, encoding="utf-8", newline="\n")
        assert text == path.read_text(encoding="utf-8")
    print("All clocks, five-reading bounds and held ties reproduced.")
