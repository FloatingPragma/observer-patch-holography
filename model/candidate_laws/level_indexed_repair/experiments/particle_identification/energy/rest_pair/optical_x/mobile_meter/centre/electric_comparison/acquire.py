"""Held intake on a common P stop: read the two complete clocks from retained receipts."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
METER = HERE.parent
args = sys.argv[1:]
A = run_path(str(METER / "continuous.py"))
P, Y, F = (A["R"][k] for k in ("P", "Y", "FAR"))
DOSES = {
    "eightPthreeMate": (8, False, {P: 7, A["R"]["PAIRS"][-1][1]: 3}),
    "threeYeightF": (8, True, {Y: 3, F: 8}),
    "fiveP": (8, False, {P: 4}),
    "sixYelevenF": (8, True, {Y: 6, F: 11}),
    "threePthreeF": (8, False, {P: 2, F: 3}),
    "blank": (8, True, {}),
    "F": (8, True, {F: 1}),
    "farMate": (8, True, {A["R"]["PAIRS"][-1][1]: 1}),
    "P": (8, False, {}),
    "Y": (8, True, {Y: 1}),
}

if __name__ == "__main__":
    assert __debug__ and args in ([], ["--record"])
    data = {}
    for width, sense in ((5, 1), (6, -1)):
        b, ids, source = A["A"]["TRAP"]["mounted"](width, sense, "flight", A["A"]["X"])
        data[f"{sense}/{width}"] = {
            k: A["run"](b, ids, *args) for k, args in DOSES.items()
        }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "receipts.json.gz"
    if args and not dest.exists():
        with dest.open("xb") as archive:
            archive.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
