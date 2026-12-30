"""Ask Y to buy service on its first receipt, without waiting for clearance."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE.parent / "acquire.py"))
physical, Y = lab["physical"], lab["Y"]
sources = tuple(path[0] for path in lab["ARMS"])


def step(bank, names):
    start = bank.credit + bank.debit
    bank.advance(limit=1)
    return {
        str(names[i]): bank.words(i)[int(start[i]) :].tobytes().hex()
        for i in np.flatnonzero(bank.credit + bank.debit != start)
    }


def challenge(bank, ids, names, budget, vacant=None):
    if vacant is not None:
        # A supplied control on a copy, never a native negative grant.
        stock = bank.stock.copy()
        assert stock[ids[vacant]] == 1
        stock[ids[vacant]] = 0
        bank = physical.Settlement(
            replace(bank.a, stock=stock, hand=bank.hand.copy(), mask=bank.mask.copy())
        ).advance()
        assert not np.any(bank.credit + bank.debit)
    batch = [ids[Y]] * budget
    trial = physical.reserve(bank, batch)
    physical.advance_reserved(trial, batch, limit=0)
    cuts = []
    while not trial.settled:
        entries = step(trial, names)
        if entries:
            cuts.append(entries)
    return cuts


def run(width):
    data = {}
    for order in (0, 1):
        cold, ids, _ = lab["apparatus"](width, order, Y)
        names = {i: u for u, i in ids.items()}
        for source in sources:
            launch = [ids[source]]
            bank = physical.reserve(cold, launch)
            physical.advance_reserved(bank, launch, limit=0)
            catch = []
            while not bank.credit[ids[Y]]:
                assert not bank.settled
                entries = step(bank, names)
                if entries:
                    catch.append(entries)
            assert bank.credit[ids[Y]] == 1 and not bank.settled
            assert bank.stock.max() == 1 and not bank.mask.any()
            data[f"{order}/{source}"] = {
                "catch": catch,
                "keep": [challenge(bank, ids, names, n) for n in range(18)],
                "withdraw": {
                    str(u): challenge(bank, ids, names, 16, u) for u in (Y, *sources)
                },
                "replace": challenge(bank, ids, names, 17, Y),
            }
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    data = run(4)
    assert data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("138 purchases and controls replay identically at collars four and seven.")
