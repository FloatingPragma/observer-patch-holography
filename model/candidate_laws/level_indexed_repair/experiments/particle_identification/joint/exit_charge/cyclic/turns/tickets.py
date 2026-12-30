"""Replay a continuous programme at three paid cadences without a lift in the service."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
TOUR = (HERE / "TICKET_PLAN.md").read_text(encoding="utf-8").split("```text\n")[1].splitlines()[0]
EVEN = (1,) * 7
FIRST = (1, 0, 2, 0, 0, 2, 1)
SECOND = (1, 0, 4, 0, 0, 0, 1)
SHIFT = (1, 0, 3, 1, 0, 0, 1)


def record(width):
    schedules = {
        "six": (FIRST, SECOND, EVEN, EVEN),
        "shift": (FIRST, SHIFT, EVEN, EVEN),
        "seven": (EVEN,) * 4,
    }
    challenges = {}
    for trial, word in (("tour", TOUR), ("hk", "UVVU"), ("kh", "VUUV")):
        script = "AAA" + "".join("AB" if x == "U" else "BA" for x in word)
        for tag, schedule in schedules.items():
            challenges[trial + "/" + tag] = (script, tuple(zip(*schedule, strict=True)))
    return LAB["record"](width, challenges)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {}
    for width in (0, 4, 5):
        data[width] = record(width)
        print("Completed", width or "whole Level 1", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "tickets.json.gz"
    if sys.argv[1:] and not file.exists():
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("All 27 continuous books reproduced.")
