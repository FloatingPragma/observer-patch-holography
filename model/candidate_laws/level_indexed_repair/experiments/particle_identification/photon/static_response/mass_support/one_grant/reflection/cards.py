"""Rebuild the opening, return, and clock comparisons from the native books."""

from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
read = run_path(str(HERE / "read.py"))["measure"]
s = read(202)
assert s == read(1)


def frame(label, setup, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=setup,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
        evidence="README.md",
    )


deck = dict(
    id="reflected-single-pulses",
    rows=["OW-29", "OW-30"],
    title="Does the early signal reverse with the guide?",
    preparation="Send one grant at a time. Six independent initial issues identify each opening. Match mirror openings by all six first payees before reading the common catcher's clock.",
    scope="These are measured route and time-of-arrival controls. A transverse field or matter phase would need an independent detector on the same flight.",
    frames=[
        frame(
            "Match all six first jobs",
            "Of 320 enrolled openings, 155 have the complete reflected first-payee menu on an independently prepared guide.",
            "The same catcher now detects 16 earliest grants from either neighbouring source. The full survey had 55 and 21.",
            "The earliest two-contact arrival is resolved by all three motor programs. All science grants, including misses, enter each count.",
            "The matched subset has different final totals, 17 and 33. The original equal-total calibration applies to the full sample.",
            [
                ("Matched openings", s["qualified"]),
                ("Early arrivals", " / ".join(map(str, s["early"]))),
                ("At clearance", " / ".join(map(str, s["final"]))),
            ],
        ),
        frame(
            "Find the first disagreement",
            "Trace each registered flight alongside its measured mirror. In both cases the native guide advances to its next door after payment.",
            "Until some seller issues a second time, the reflected sequence stays exact. Its second issue takes the two guides in different directions.",
            "The receiver can distinguish the early sign: seven opening-only controls give seven arrivals on one side and zero on the other. The reflected controls reverse them.",
            "The 930 ordered comparisons include reversed comparisons of the same native records.",
            [
                ("Completely mirrored", s["fullMirror"]),
                ("Split at first repeated seller", s["firstRepeat"]),
                ("Early control, then reverse", "7 / 0 → 0 / 7"),
            ],
        ),
        frame(
            "Let the same catcher date both flights",
            "Keep the emitter and final payer at 0. Three initial paid jobs identify nine pairs in which both grants must arrive from that same payer.",
            "The catcher receives the direct and reflected arrivals after three and five ticks when a full motor turn follows each science payment.",
            "Under the slower clock, both of those same arrivals fall on tick two. The recorded intervening guide payments still distinguish them.",
            "Twelve other reflected grants in the wider gate leave by another outlet. They remain counted as misses.",
            [
                ("Wider opening gate", s["centreCohort"]),
                ("Doubly delivered", s["both"]),
                ("Slower dates", "2 / 2"),
            ],
        ),
    ],
)
raw = (json.dumps(deck, ensure_ascii=False, indent=2) + "\n").encode()
if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
    raise SystemExit("Use assertions. --write creates the replay.")
if sys.argv[1:]:
    (HERE / "replay.json").write_bytes(raw)
assert (HERE / "replay.json").read_bytes() == raw
