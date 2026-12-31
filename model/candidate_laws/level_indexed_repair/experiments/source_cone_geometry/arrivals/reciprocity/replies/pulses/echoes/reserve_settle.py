"""Test the phase calibration with an unsaturated inlet at observer 562."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "branch_settle.py"))


def capture():
    readers = sorted({*B["LEFT"], *B["RIGHT"], 514, 516, 527, 562})
    for reverse in (False, True):
        base = B["prepare"](reverse, False)
        stock = base.stock.copy()
        assert stock[562] == 3001
        stock[562] -= 2750
        stock[0] += 2750
        row = B["settle"](replace(base, stock=stock), readers)
        print(reverse, row["digest"], flush=True)
        yield dict(straight=False, reverse=reverse, **row)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    B["A"]["save"](HERE / "reserve.json.gz", list(capture()), bool(sys.argv[1:]))
