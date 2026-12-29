"""Rebuild the three clock-gated spatial-work frames from both released archives."""

import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
read = run_path(str(HERE / "read.py"))["analyze"]
stats = read(202)
assert stats == read(1)


def frame(label, prep, observe, clock, reading, values):
    return dict(
        label=label,
        substrate=prep,
        observer=observe,
        clock=clock,
        reading=reading,
        values=[dict(label=n, value=str(v)) for n, v in values],
        evidence="README.md",
    )


deck = dict(
    id="three-tick-ring-work",
    rows=["OW-30"],
    title="What can two sellers predict in three ticks?",
    preparation="Release one extra unit into the six-station ring. Observer 32670721 dates its returns by a separately funded motor. Six sellers on matched copies price both ring directions.",
    scope="The laboratory actively retires clock deposits. The spatial period of an observer’s chosen filter and a return interval do not by themselves identify a matter wavelength or frequency.",
    frames=[
        frame(
            "Time every eligible six-contact return",
            "Keep every such return completed before the science unit enters the motor branch. Two earlier examples provide the timing calibration.",
            "At both levels the source records the forecast number of motor payments between its two scientific departures on all 58 newly timed windows.",
            "Only the source counts the independent motor’s arrivals. Its clock is still running in the source-off control.",
            "Equal registered durations include full ring circuits and turnarounds.",
            [
                ("Every window", "3 ticks"),
                ("Previously undated", stats["held"]),
                ("All eligible returns", stats["eligible"]),
            ],
        ),
        frame(
            "Ask two neighbours for the four hidden readings",
            "At the start and end of the return, each seller prices actual jobs in both directions. Learn the five resulting patterns on the first half of the enrolled openings.",
            "On the second half, the signed prices at 33363969 and 33360896 predict all four withheld readings, including the direction of a full circuit.",
            "Every held pattern belongs to the same three-tick gate at observer 32670721.",
            "A single seller cannot distinguish all five kinds of return.",
            [
                ("Commissioning windows", stats["commissioned"]),
                (
                    "Held predictions",
                    f"{stats['twoSellerTests']} / {stats['twoSellerTests']}",
                ),
            ],
        ),
        frame(
            "Compare two spatial filters",
            "Sum the six price changes, then repeat with alternating signs around the same ring.",
            "In the clocked full circuit the two filters read −18 and 0. In the equal-duration opposite-station turnaround they read 0 and 6.",
            "Both comparisons last three payments of the same motor. The spatial weights were set by the laboratory.",
            "The five price patterns have affine dimension four. A single fixed complex mode measured by fixed-reference intensity can supply at most three.",
            [
                ("Circuit: sum / alternating", f"{sum(stats['example85'])} / 0"),
                (
                    "Turnaround",
                    f"0 / {sum((-1) ** i * a for i, a in enumerate(stats['example161']))}",
                ),
                ("Measured determinant", stats["minor"]),
            ],
        ),
    ],
)
raw = (json.dumps(deck, ensure_ascii=False, indent=2) + "\n").encode()
if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
    raise SystemExit("Enable assertions; --write creates the replay.")
if sys.argv[1:]:
    (HERE / "replay.json").write_bytes(raw)
assert (HERE / "replay.json").read_bytes() == raw
