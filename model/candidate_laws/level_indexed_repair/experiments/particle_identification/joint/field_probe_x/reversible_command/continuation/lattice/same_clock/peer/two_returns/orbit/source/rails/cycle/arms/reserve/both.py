"""Vary both near stations independently on fresh copies at one reserve."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))


def measure(level, side):
    a, ids = A["setup"](level, side, False, False)
    rows = []
    for m, n in product(range(8), repeat=2):
        stock = a.stock.copy()
        stock[[ids[i] for i in (3, 7, 9)]] += 224
        stock[ids[7]] += 1
        stock[ids[6]] += m
        stock[ids[8]] += n
        app = replace(a, stock=stock)
        row = A["run"](app, ids, "", False)
        assert row == A["run"](app, ids, "", True)
        rows.append(dict(m=m, n=n, stock=stock[ids].tolist(), **row))
    print(level, side, len(rows), flush=True)
    return dict(level=level, side=side, ids=ids, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Keep assertions. --record writes a new archive.")
    tests = [measure(level, side) for level in (2, 202) for side in (1, 2)]
    raw = json.dumps(tests, sort_keys=True, separators=(",", ":")).encode()
    print(sha256(raw).hexdigest(), flush=True)
    out = HERE / "both.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
