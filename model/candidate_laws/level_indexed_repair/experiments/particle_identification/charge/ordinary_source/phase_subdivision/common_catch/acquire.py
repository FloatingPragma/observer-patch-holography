"""Pause and resume one ordinary grant on the full Level 5 bank for each donor."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parents[1] / "caught_response/full_books/acquire.py"))
CATCH = 1574
CUTS = {
    168: 144,
    0: 284,
    20: 254,
    2: 256,
    80: 192,
    8: 252,
    12: 252,
    18: 246,
    4: 274,
    10: 250,
    CATCH: 0,
}


def station(bank):
    pages = json.dumps(
        list(bank.journal(CATCH)), sort_keys=True, separators=(",", ":")
    ).encode()
    return dict(record=R["local"](bank, CATCH), digest=sha256(pages).hexdigest())


def shot(bank, source, through):
    child = R["reserve"](bank, [source])
    R["advance_reserved"](child, [source], limit=0)
    if through:
        child.advance(limit=through)
    assert int((child.debit - bank.debit).sum()) == through
    assert np.flatnonzero(child.stock[:-1] > 1).tolist() == [CATCH]
    assert child.stock[CATCH] == 2
    if through:
        assert child.credit[CATCH] == 2320 and child.debit[1571] == 2322
    cut = station(child)
    child.advance()
    assert child.settled and child.stock[-1] == bank.stock[-1] + 1
    assert np.array_equal(child.stock[:-1], bank.stock[:-1])
    assert np.array_equal(child.sent, child.expected[2])
    new = child.debit + child.credit - bank.debit - bank.credit
    books = {}
    for u in np.flatnonzero(new):
        first = int(bank.credit[u] + bank.debit[u])
        books[int(u)] = [
            int(bank.hand[u]),
            int(bank.debit[u]),
            int(bank.credit[u]),
            child.words(u)[first:].tobytes().hex(),
        ]
    return dict(
        through=through,
        cut=cut,
        end=station(child),
        issues=int(new.sum() // 2) + 1,
        books=books,
    )


def main():
    bank = R["Settlement"](R["prepare"](5, placement=1, seed=87491, stock=4)).advance()
    assert bank.settled and bank.debit.sum() == 83561081
    assert np.array_equal(bank.stock[:-1], bank.a.active[:-1])
    before = station(bank)
    bank.advance()
    assert station(bank) == before and bank.debit.sum() == 83561081
    cases = {}
    for u, n in CUTS.items():
        cases[u] = shot(bank, u, n)
        print(u, n, cases[u]["issues"], cases[u]["cut"]["record"]["marks"], flush=True)
    payload = json.dumps(
        dict(blank=before, cases=cases), sort_keys=True, separators=(",", ":")
    ).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(payload, mtime=0))
    assert payload == gzip.decompress(archive.read_bytes())


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
