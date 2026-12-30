"""Fire each prospective two-volley series on a fresh copy of the quiet opening."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FIRST = run_path(str(HERE.parent / "acquire.py"))
PULSES = FIRST["PULSES"]


def second_baseline(opening, pairs, loc, register, words, clock, bids):
    (edge,) = [
        (h, x) for h, x in pairs if h % 1_000_000 == 788046 and x % 1_000_000 == 788045
    ]
    return {
        str(budget): PULSES["trains"](
            opening,
            pairs,
            loc,
            register,
            words,
            clock,
            bids,
            budgets=(budget, budget),
            modes=("on_reply",),
            edge=edge,
        )
        for budget in (4, 6, 8)
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    payload = {
        str(width): PULSES["SOURCE"]["mount"](
            width, continuation=second_baseline, pending_at_20=False
        )
        for width in (14, 18)
    }
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Both Level 202 collars reproduced the new H–X echo books.")
