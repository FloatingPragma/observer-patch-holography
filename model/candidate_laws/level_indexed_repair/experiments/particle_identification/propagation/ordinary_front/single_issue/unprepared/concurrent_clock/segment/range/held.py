"""Test the independently forecast range reversal at a sufficient dose on fresh hands."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE / "acquire.py"))["PILOT"]["OLD"]["BASE"]
HOMES = (1582, 1979, 3432)
DOSE = 679


def acquire():
    op = SOURCE["prepare"](202, seed=1487, stock=1)
    sites = np.flatnonzero(op.active)
    watch = sorted(
        set(HOMES) | {int(v) for u in HOMES for v in op.near[u] if v != op.sink}
    )
    roster = {
        u: [op.near[u].tolist(), op.priority[u].tolist(), int(op.hand[u]), 0, 0]
        for u in watch
    }
    rows = {}
    for donor in HOMES:
        stocks = op.stock.copy()
        stocks[donor] += DOSE
        bank = SOURCE["Settlement"](replace(op, stock=stocks)).advance()
        assert (
            bank.settled and np.all(bank.stock[sites] == 1) and bank.stock[-1] == DOSE
        )
        rows[donor] = {
            "books": {u: bank.words(u).tobytes().hex() for u in watch},
            "collected": int(bank.stock[-1]),
        }
    return dict(dose=DOSE, seed=1487, sink=op.sink, roster=roster, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "held.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Reproduced held range on stock-one seed 1487.")
