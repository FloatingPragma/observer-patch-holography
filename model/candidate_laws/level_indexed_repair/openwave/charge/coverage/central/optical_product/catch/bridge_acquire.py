"""Test the integer common to two receiver comparisons, including hidden B grants."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
STOP = run_path(str(HERE / "capture.py"))
MENU = ["X" * i for i in range(8)] + [
    "D",
    "DD",
    "DDD",
    "XB",
    "B",
    "DB",
    "BBBB",
    "DBDB",
    "DBBBBB",
    "BBBBBBBB",
    "BBDDXXD",
    "XXXBBBDDD",
]


def measure(width, sense):
    opening = STOP["EXP"]["prepare"](width, sense, "flight")
    return dict(
        held=STOP["survey"](*opening, held=True, menu=MENU),
        released=STOP["survey"](*opening, menu=MENU),
        stops=STOP["comparison"](width, sense, held=True),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = measure(3, 1)
    for width, sense in ((4, -1), (3, -1), (4, 1)):
        assert data == measure(width, sense)
    path = HERE / "bridge.json.gz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both clocks matched for 20 shared preparations and six held controls, two senses, two collars."
    )
