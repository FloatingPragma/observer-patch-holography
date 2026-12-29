"""Record every single-launch flight on one cleared whole Level 0 sphere."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE.parents[2] / "cut_variance/acquire.py"))


def capture():
    opening = NATIVE["prepare"](0, seed=1499, stock=4, reverse_priority=True)
    bank = NATIVE["Settlement"](opening).advance()
    assert bank.settled and (bank.stock[bank.a.active] == 1).all()
    return {
        h: NATIVE["paid_words"](bank, NATIVE["settle"](bank, [h]))
        for h in range(bank.a.sink)
        if bank.a.active[h]
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    path = HERE / "whole0.json.gz"
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as dest:
            dest.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Verified all 38 whole-Level-0 flights.")
