"""A genuine flight and its local substitute, with a priced vacancy on both cuts."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
WORK, CORE, READER = (PARENT[k] for k in ("WORK", "CORE", "R"))
SOURCE, CATCH = 3048, 3227


def price(parent):
    trial = deepcopy(parent)
    attempts = []
    for amount in range(3):
        if amount:
            CORE.advance_reserved(trial, [CATCH], limit=0)
        ticket = WORK["pay"](trial, CATCH)
        attempts.append(ticket)
        if ticket is not None:
            return attempts
    raise AssertionError("Two vacancy grants should buy the job.")


def run():
    entry = READER["load"](READER["UN"] / "seeds202.json.gz")["1480"]
    op = WORK["prepare"](202, seed=1480)
    ids = {WORK["name"](op, i): i for i in range(op.sink)}
    bank = CORE.reserve(WORK["Settlement"](op), [SOURCE, CATCH, CATCH])
    bank.advance(limit=entry["firstCut"])
    frames = {}
    for i, t in enumerate(entry["lastWalk"]):
        u = ids[t[0]]
        if i in (247, 251):
            assert u == SOURCE and np.flatnonzero(bank.stock[:-1] > 1).tolist() == [
                SOURCE
            ]
            assert np.all(bank.stock[np.flatnonzero(op.active)] >= 1)
            for vacant in (False, True):
                for origin in ("retained", "substitute"):
                    child = deepcopy(bank)
                    if origin == "substitute":
                        child.stock[SOURCE] -= 1
                        child.stock[op.sink] += 1
                    if vacant:
                        child.stock[CATCH] -= 1
                        child.stock[op.sink] += 1
                    before = child.stock.copy()
                    grants = [SOURCE] if origin == "substitute" else []
                    opening = [int(before[u]) for u in (SOURCE, CATCH)]
                    cold = price(child)
                    CORE.advance_reserved(child, grants)
                    assert child.settled
                    changed = np.flatnonzero(
                        (child.credit != bank.credit) | (child.debit != bank.debit)
                    )
                    books = {}
                    for k in map(int, changed):
                        credit, debit = int(bank.credit[k]), int(bank.debit[k])
                        books[k] = [
                            credit,
                            debit,
                            child.words(k)[credit + debit :].tobytes().hex(),
                        ]
                    diff = {
                        int(k): int(child.stock[k] - before[k])
                        for k in np.flatnonzero(child.stock != before)
                    }
                    frames[f"{i}/{int(vacant)}/{origin}"] = dict(
                        science=dict(books=books, stock=diff),
                        grants=grants,
                        opening=opening,
                        cold=cold,
                        closing=price(child),
                    )
        if i == 251:
            break
        before = int(bank.debit[u])
        while bank.debit[u] == before:
            bank.advance(limit=1)
        v = ids[t[1]]
        assert [
            WORK["name"](op, u),
            WORK["name"](op, v),
            int(bank.words(u)[-1]),
            int(bank.words(v)[-1]),
            int(bank.debit[u]),
            int(bank.credit[v]),
        ] == t
    return frames


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    blob = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        archive.write_bytes(gzip.compress(blob, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == blob
    print("Reproduced all eight continuations and their sixteen paid catcher audits.")
