"""Measure the complete loading history for equal-budget hidden compositions."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
P, Y, T, N = (A[k] for k in ("P", "Y", "T", "N"))
DOSES = {
    "empty": (),
    "T": ((T, 1),),
    "N": ((N, 1),),
    "nineteen-P": ((P, 19),),
    "mixture": ((T, 5), (Y, 7), (N, 7)),
    "substitute": ((T, 5), (Y, 6), (N, 7), (P, 1)),
    "four-P-seven-Y": ((P, 4), (Y, 7)),
    "seven-P-four-Y": ((P, 7), (Y, 4)),
}
if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    samples = {}
    for width, sense in ((3, 1), (4, -1)):
        tickets, cuts = A["flight"](width, sense)
        rows = {
            mode: {k: A["survey"](cuts[P], P, mode, dose) for k, dose in DOSES.items()}
            for mode in A["PERIOD"]
        }
        samples[f"{width}/{sense}"] = dict(tickets=tickets, rows=rows)
    raw = json.dumps(samples, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "counts.json.gz"
    if sys.argv[1:] and not dest.exists():
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
