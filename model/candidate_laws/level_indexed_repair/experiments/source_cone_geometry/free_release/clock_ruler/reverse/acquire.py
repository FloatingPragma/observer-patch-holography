"""Run the previously calibrated echo protocol with the payer and reflector exchanged."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PULSES = run_path(str(HERE.parent / "acquire.py"))["PULSES"]


def returns(opening, pairs, loc, register, words, clock, bids):
    target = 788046
    experiments = {}
    for caller in (788043, 788045):
        (edge,) = [
            (s, t) for s, t in pairs if s % 1000000 == caller and t % 1000000 == target
        ]
        for budget in (6, 8):
            experiments[f"{caller}-{budget}"] = PULSES["trains"](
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
    return experiments


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record creates a missing archive.")
    data = {
        str(w): PULSES["SOURCE"]["mount"](w, continuation=returns, pending_at_20=False)
        for w in (14, 18)
    }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Both opposite-caller experiments reproduced on both patches.")
