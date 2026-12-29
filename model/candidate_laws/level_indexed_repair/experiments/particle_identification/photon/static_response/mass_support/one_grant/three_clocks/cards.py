"""Build the replay from both sets of three-clock records."""

from fractions import Fraction as F
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "read.py"))


def frame(label, apparatus, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=apparatus,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[{"label": k, "value": str(v)} for k, v in values],
        evidence="README.md",
    )


def build():
    h = reader["inspect"](202)
    assert h == reader["inspect"](1)
    fast, slow = reader["compare"](h)
    gap = 3 * (reader["mean"](slow) - reader["mean"](fast))
    ratio = (reader["gain"](fast, F(1, 2)) / reader["gain"](slow, F(1, 2))) ** 3
    return dict(
        id="three-catcher-reciprocity",
        rows=["OW-29", "OW-30"],
        title="Five routes predict the sixth arrival time",
        preparation="Release one grant per trial from three sources. Each of three catchers opens its book with a payment from its own motor. All sources use the same 320 door openings.",
        scope="A calibration test for signals on this guide. The cyclic door order accounts for the directional timing. Measuring light or matter waves requires a field or phase comparison on the same flight.",
        frames=[
            frame(
                "Count every direction",
                "Use three senders and their three exterior catchers on the six-station ring.",
                "Each catcher receives the same total from either remote source. The other launches exit elsewhere.",
                "Each motor continues to pay its catcher through the end of the trial, even when the science grant misses.",
                "Terminal delivery alone passes the reciprocal test.",
                [
                    ("Launches per source", 320),
                    ("One direction", fast.total()),
                    ("Reverse", slow.total()),
                ],
            ),
            frame(
                "Hide one timed route",
                "Allow a different delay at every source and every detector, and a reciprocal delay for each pair.",
                "Five means forecast the held delivery from 32670721 to 32674310. This catcher also dates that actual arrival.",
                "Calibrate each receiver on direct single-contact trials. Two clock schedules reproduce the comparison.",
                "The measured delay is shorter than the reciprocal forecast.",
                [
                    ("Predicted mean", reader["mean"](fast) + gap),
                    ("Measured mean", reader["mean"](fast)),
                    ("Difference", gap),
                ],
            ),
            frame(
                "Compare early arrivals",
                "At each receiver, consider the two incoming directions with equal final delivery counts.",
                "Every catcher already has more of the early direction by its third calibrated interval. Each later gate preserves the ordering.",
                "Any strictly increasing dating at each catcher preserves the shorter mean on this finite enrollment.",
                "When each extra interval halves the weight of a hit, a reciprocal channel with separate source and detector filters predicts a directional product ratio of one.",
                [
                    ("By interval three", f"{fast[3]} / {slow[3]}"),
                    ("Terminal product ratio", 1),
                    ("Time-weighted ratio", f"{float(ratio):.2f}"),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Use assertions. --write creates the replay.")
    raw = (json.dumps(build(), indent=2, ensure_ascii=False) + "\n").encode()
    if sys.argv[1:]:
        (HERE / "replay.json").write_bytes(raw)
    assert (HERE / "replay.json").read_bytes() == raw
