"""Take paid price panels and independent receipts on the actual optical incidence."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
LAB = PARENT["LAB"]
A, B, C = PORTS = PARENT["PORTS"]
T = PARENT["T"]


def acquire(width):
    mesh, ids, rail = PARENT["setup"](width, 1, A, A, False, False)
    bank = LAB["SP"]["Settlement"](mesh).advance()
    optical = PARENT["READ"]["path_of"](
        LAB["archive"]["runs"]["1/flight"][0]["history"], 1940
    )
    path = optical[:-1] + rail + [T]
    bank = LAB["reserve"](bank, [ids[1940]])
    LAB["admit"](bank, [ids[1940]], limit=0)
    bank.advance(limit=len(path) - 1)
    assert bank.credit[ids[T]] == 1 and not bank.debit[ids[T]]

    def panel(b):
        return {str(u): PARENT["price"](b, ids, u) for u in [T, *PORTS]}

    rows = []

    def trial(donors, payers):
        grants = Counter(ids[u] for u in donors)
        fork = LAB["reserve"](bank, grants)
        LAB["admit"](fork, grants, limit=0)
        start = {u: len(fork.words(ids[u])) for u in [T, *PORTS]}
        receipts = []
        for u in payers:
            event = LAB["paid"](fork, ids, u)
            assert event is not None
            receipts.append([u, *event])
        books = {
            str(u): fork.words(ids[u])[n:].tobytes().hex() for u, n in start.items()
        }
        rows.append(
            dict(grants=donors, receipts=receipts, books=books, final=panel(fork))
        )

    for total in range(4):
        for a in range(total + 1):
            for b in range(total - a + 1):
                donors = [A] * a + [B] * b + [C] * (total - a - b)
                trial(donors, donors)
    trial([T, T], [T, T, T])
    trial([B, C], [C, B])
    return dict(opening=panel(bank), trials=rows)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    rows = acquire(3)
    assert rows == acquire(4)
    content = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(gzip.compress(content, mtime=0))
    assert gzip.decompress(target.read_bytes()) == content
    print(
        "Replayed the optical incidence and 22 independent continuations on both collars."
    )
