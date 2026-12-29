"""Free release from T and four independently set doors. Hold out T's price."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE.parent / "acquire.py"))
T, A, B, O, Z = (prior[k] for k in ("T", "A", "B", "RECEIVER", "Z"))
PI, lab, post, sphere = (prior[k] for k in ("PI", "lab", "post", "sphere"))
price = prior["price"]

def acquire(width, reverse):
    prev = prior["base"]["read"](PI / "joint/recurring_charge/books.json.gz")
    reporters = prev["reporters"]
    panels = []
    for priority in (0, 1):
        active = set(reporters) | {32676991, 32670733}
        bare, ids, roster = lab["apparatus"](width, priority, False, active)
        runs = []
        for doors in product(range(3), repeat=4):
            stock = np.zeros_like(bare.a.stock)
            hand = np.zeros_like(bare.a.hand)
            for u, i in zip((T, A, O, B), doors, strict=True):
                hand[ids[u]] = i
                stock[ids[u]] = 1
            base = replace(bare.a, hand=hand, stock=stock, mask=np.zeros_like(bare.a.mask))
            cold = sphere.Settlement(base).advance()
            assert cold.settled and not lab["counts"](cold).any()
            for units in range(1, 10):
                bank = post(cold, ids, [T] * (units - 1))
                hidden = price(bank, ids, [T])[str(T)]
                initial = lab["counts"](bank)
                bank.advance(reverse=reverse)
                assert bank.settled
                record = lab["delta"](bank, initial)
                # The question is on a continuation. Stop after the first paid answer.
                follow = post(bank, ids, [T])
                reading = prior["attempt"](follow, ids, T)
                assert reading[1] == 0
                follow.advance(reverse=reverse)
                assert follow.settled
                runs.append(dict(doors=doors, units=units, words=record, price=hidden,
                                 query=reading[2]))
        panels.append(dict(priority=priority, roster=roster, runs=runs))
    return panels


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    records = acquire(5, False)
    assert records == acquire(9, True)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "outside.json.gz"
    if args.record:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("All 1,458 free releases replay at widths five and nine.")
