"""Native paired releases with published source addresses on a complete sphere."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from opening import prepare  # noqa: E402
from engine import Settlement  # noqa: E402
from continuation import reserve, advance_reserved as admit  # noqa: E402

U, V, A = 416, 387, 389
CATCHERS = (83, 417)
BIDS = (2, 3, 4)


def block(bank):
    n = bank.credit + bank.debit
    bank.advance(limit=1)
    end = bank.credit + bank.debit
    return {
        int(u): bank.words(u)[n[u] :].tobytes().hex() for u in np.flatnonzero(end != n)
    }


def run(cold, donors, cut):
    bank = reserve(cold, donors)
    initial = donors if cut is None else donors[:1]
    admit(bank, initial, limit=0)
    steps = []
    if cut is not None:
        while len(steps) < cut:
            assert not bank.settled
            words = block(bank)
            if words:
                steps.append(words)
        admit(bank, donors[1:], limit=0)
    while not bank.settled:
        words = block(bank)
        if words:
            steps.append(words)
    return bank, steps


def assay(bank, c, bids):
    g = [A] * bids[0] + [c] * bids[1]
    tested = reserve(bank, g)
    admit(tested, g, limit=0)
    # Both catchers are on the same lane. The first paid half-service ends
    # before a downstream receiver may reissue anything.
    for _ in range(2):
        words = block(tested)
        if words:
            return words
    raise AssertionError("No paid assay issue")


def acquire():
    op = prepare(2, stock=1)
    assert np.array_equal(np.array(op.names), np.arange(len(op.names)))
    chart = {
        u: [list(map(int, op.near[u])), list(map(int, op.priority[u]))]
        for u in range(op.sink)
        if op.active[u]
    }
    result = {"chart": chart, "sink": op.sink, "rows": {}}
    for seed in range(1477, 1485):
        opening = prepare(2, stock=1, seed=seed)
        for c in CATCHERS:
            s = opening.stock.copy()
            s[[A, c]] = 0
            cold = Settlement(
                replace(opening, stock=s, mask=np.zeros_like(opening.mask))
            ).advance()
            assert cold.settled and not cold.debit.any()
            rows = {}
            result["rows"][f"{seed}/{c}"] = rows
            total = {}
            for name, donors in (
                ("blank", []),
                ("u", [U]),
                ("v", [V]),
                ("joint", [U, V]),
            ):
                bank, pages = run(cold, donors, None)
                total[name] = int(bank.debit.sum())
                bills = {(i, j): assay(bank, c, (i, j)) for i in BIDS for j in BIDS}
                rows[name] = {
                    "science": pages,
                    "bids": {f"{i}/{j}": w for (i, j), w in bills.items()},
                }
                if name == "joint":
                    final = [x.copy() for x in (bank.hand, bank.stock, bank.sent)]
            for name, a, b in (("u", U, V), ("v", V, U)):
                n = total[name]
                cuts = range(n + 1) if seed == 1477 else sorted({0, n // 2, n})
                for cut in cuts:
                    bank, pages = run(cold, [a, b], cut)
                    assert all(
                        np.array_equal(x, y)
                        for x, y in zip((bank.hand, bank.stock, bank.sent), final)
                    )
                    bid = (4 - int(bank.stock[A]), 4 - int(bank.stock[c]))
                    rows[f"{name}/{cut}"] = {
                        "science": pages,
                        "winning_bid": bid,
                        "work": assay(bank, c, bid),
                    }
        print("Checked both catcher settings on seed", seed, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
