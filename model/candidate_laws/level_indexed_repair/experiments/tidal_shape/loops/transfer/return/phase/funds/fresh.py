"""The same 98 grant pairs, with both 14 and 46 funded at seven."""

import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
S = A["S"]


def acquire():
    orders = {
        f"{x}-{y}": ((None, 31, x - 7), (None, 50, y - 7))
        for x, y in product(range(4, 11), repeat=2)
    }
    out = {}
    for v in (14, 46):

        def run(rev):
            return A["L"]["record"](
                rev, False, readers=(v, 31), transfers=orders, arms=(S["A"], S["B"])
            )

        records = run(False)
        assert records == run(True)
        for arm, cases in records.items():
            for label, trial in cases.items():
                marks = trial.pop("front")[str(v)]
                entry = out.setdefault(arm, {}).setdefault(label, dict(trial, front={}))
                assert entry == dict(trial, front=entry["front"])
                entry["front"][str(v)] = marks
        print(v, "both service orders agree")
    return json.dumps(out, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    raw = acquire()
    file = HERE / "fresh.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("98 new purchases checked")
