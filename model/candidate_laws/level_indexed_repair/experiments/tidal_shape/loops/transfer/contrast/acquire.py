"""Reproduce the two shared closes at 110 and the twelve-buyer controls."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "listener_native.py"))
KERNEL = LAB["LAB"]
ARMS = ("3,3,0,0,0", "4,1,1,0,0")
PULSES = ((2, 2), (3, 3), (2, 1))


def purchases(name, row):
    for x, y in PULSES:
        yield f"{x}{y}1", {79: x, 83: y, 147: 1}
    for target in ((0,) if name == ARMS[0] else (5, 14)):
        funds = {int(i): v for i, v in row["collar"]["grants"].items()}
        funds[44] -= 1
        funds[target] += 1
        yield f"to{target}", funds


def acquire(priority, reverse):
    a = KERNEL["prepare"](202, seed=1477)
    stock = np.zeros_like(a.stock)
    stock[list(KERNEL["layers"](a))] = 1
    if priority:
        a.priority[27] = a.priority[27, ::-1].copy()
    mesh, ids = LAB["swap"](replace(a, stock=stock, mask=np.zeros_like(a.mask)), 110, 83)
    assert all(mesh.address(ids[u]) == a.address(u) for u in range(a.sink))

    def keyed(grants):
        return {int(ids[u]): v for u, v in grants.items()}

    def clear(base, grants):
        q = keyed(grants)
        bank = KERNEL["reserve"](base, q)
        KERNEL["advance_reserved"](bank, q, reverse=reverse)
        assert bank.settled and not bank.remaining
        return bank

    # Repeat the registered q97 cut. Add the second unit on the first new
    # receipt at 18, then finish the paid preparation before the comparison.
    bank = clear(KERNEL["Settlement"](mesh).advance(), {5: 97})
    stop = bank.credit[ids[18]]
    bank = KERNEL["reserve"](bank, keyed({9: 1, 18: 1}))
    KERNEL["advance_reserved"](bank, keyed({9: 1}), limit=0)
    while bank.credit[ids[18]] == stop:
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)
    KERNEL["advance_reserved"](bank, keyed({18: 1}), reverse=reverse)
    assert bank.settled and not bank.remaining
    opened = clear(bank, {0: 1})
    records = {}
    for name in ARMS:
        row = LAB["SOURCE"][name]
        paid = dict(zip((5, 12, 25, 35, 27), map(int, name.split(",")), strict=True))
        cut = clear(clear(opened, {k: v for k, v in paid.items() if v}), {7: 1})
        start = cut.credit + cut.debit

        def initial(u):
            return [int(x[ids[u]]) for x in (cut.credit, cut.debit, cut.stock, cut.hand)]

        assert all(initial(int(k)) == v for k, v in row["start"].items())
        records[name] = {}
        for label, grants in purchases(name, row):
            run = clear(cut, grants)
            words = {str(ids[i]): run.words(i)[start[i]:].tobytes().hex()
                     for i in np.flatnonzero(run.credit + run.debit != start)}
            extra = {}
            for k in words.keys() - row["roster"].keys():
                u = int(k)
                extra[k] = [a.near[u].tolist(), a.priority[u].tolist(), initial(u)]
            front = {str(u): run.front[i, cut.credit[ids[u]]:run.credit[ids[u]]].tolist()
                     for i, u in enumerate((110, 83))}
            records[name][label] = dict(extra=extra, words=words, front=front,
                                        loss=int(run.stock[mesh.sink] - cut.stock[mesh.sink]))
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive once.")
    data = [acquire(p, False) for p in (False, True)]
    assert data == [acquire(p, True) for p in (False, True)]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())
