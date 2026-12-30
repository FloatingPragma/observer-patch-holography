"""One source contrast, driven at 1 or divided at 1 from motor 4 or 6."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
A = LAB["A"]


def release(start, motor, after, reverse):
    assert start.stock[1] == start.stock[2] == start.stock[motor] == 1
    bank = A["reserve"](start, {motor: 300, 2: 2})
    A["advance_reserved"](bank, {motor: 300}, limit=0)
    trigger = after
    while not bank.settled:
        previous = bank.debit.copy()
        bank.advance(limit=1, reverse=reverse)
        for u in {1, motor}:
            n = int(bank.debit[u]-previous[u])
            if not n:
                continue
            assert n == (3 if u == motor else 1)
            for door in bank.words(u)[-n:]:
                v = int(bank.a.near[u, int(door)])
                if v == 1:
                    continue
                assert v != bank.a.sink and bank.stock[v] > 0
                bank.stock[v] -= 1
                bank.stock[bank.a.sink] += 1
        if trigger and bank.credit[2]-start.credit[2] == trigger:
            assert bank.debit[2] == start.debit[2]
            A["advance_reserved"](bank, {2: 1}, limit=0)
            trigger = 0
    assert not trigger
    assert int(bank.stock.sum()-start.stock.sum()) == 300+int(bool(after))
    assert np.all(bank.stock >= 0) and np.all(bank.stock[:-1] <= 1)
    cuts = start.credit+start.debit
    return {str(u): bank.words(u)[cuts[u]:].tobytes().hex()
            for u in map(int, np.flatnonzero(bank.credit+bank.debit != cuts))}


def capture(record):
    mesh = A["prepare"](202, seed=2026)
    stock = np.zeros_like(mesh.stock)
    stock[list(A["layers"](mesh))] = 1
    bank = A["Settlement"](LAB["replace"](mesh, stock=stock, mask=np.zeros_like(mesh.mask))).advance()
    old = LAB["load"](HERE.parent.parent / "books.json.gz")
    extra = LAB["load"](HERE.parent.parent / "projected/neighbours.json.gz")
    key = "202/2026"
    result = {}
    for reverse in (False, True):
        for source in (3, 7):
            start, paid = LAB["LAB"]["shot"](bank, source, 96, reverse=reverse)
            assert paid == LAB["PRE"]["LAB"]["source_pages"](old[key], extra[key], source, 96)
            for motor in (1, 4, 6):
                for after in (0, 2, 7, 13):
                    name = f"{source}/{motor}/{after}"
                    pages = release(start, motor, after, reverse)
                    if reverse:
                        assert result[name] == pages
                    else:
                        result[name] = pages
    file = HERE / "divider.json.gz"
    if record:
        data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        with file.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert LAB["load"](file) == result
    print(len(result), "matching releases and controls", sha256(file.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first capture.")
    capture(bool(sys.argv[1:]))
