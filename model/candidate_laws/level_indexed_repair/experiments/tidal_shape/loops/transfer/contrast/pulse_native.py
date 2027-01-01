"""Reacquire the two purchases on either side of the final pulse."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "launch_native.py"))

if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive once.")
    keys = [key for key, *_ in LAB["TEST"]["matched"]()]
    assert len(set(keys)) == len(keys) == 48
    LAB["write_once"]("pulse.json.gz",
                      LAB["collect"](keys, ((149, 20, 21), (149, 20, 22))))
    LAB["write_once"]("reply.json.gz", LAB["collect"](keys, ((149, 20, 23),)))
