"""Locate the first interaction between equal central drives and withhold returns."""

from runpy import run_path
from pathlib import Path
import gzip
import sys
import json
import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))


def acquire():
    bank = A["field_and_flight"]()
    assert bank.fingerprint() == A["chart"]["baseline"]["parent"]["postflight"]
    roots = A["initial"]
    output = []
    for n in range(1, 10):
        for src in ([roots[0]], [roots[1]], roots):
            grants = {u: n for u in src}
            free = A["reserve"](bank, grants)
            A["admit"](free, grants)
            assert free.settled
            records, total = A["stage"](bank, grants, False)
            assert np.array_equal(total, A["counts"](free, bank))
            output.append([grants, A["tapes"](free, A["mark"](bank)), records])
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "doses.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("27 held, reopened and free comparisons reproduced.")
