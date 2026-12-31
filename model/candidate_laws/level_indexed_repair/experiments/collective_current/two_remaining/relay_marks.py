"""What can neighbouring observers confirm at the close of this intake?"""

from collections import Counter
import gzip
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "prefix.py"))
R = P["R"]


def local_books(pages):
    books = {}
    for key, raw in pages.items():
        # A longer uninterrupted issue run could contain multiple dispatches.
        # This reader handles only one group per run.
        for _, block in groupby(bytes.fromhex(raw), lambda b: b % 8 < 3):
            assert len(list(block)) <= 3
        books[int(key)] = R["Ledger"](int(key), raw)
    return books


def heard(book, index, peer):
    return index is not None and any(v == peer for v, _ in book.blocks[index])


def reply(books, v, u, n):
    """Report on v's nth payment to u. Inspect only the preceding intakes."""
    at = books[v].sends[u, n]
    if heard(books[v], at, u):
        return 1
    if not at or not heard(books[v], at - 1, u):
        return 0
    for w, k in books[v].blocks[at]:
        if w in books and heard(books[w], books[w].sends[v, k], v):
            return 2
    return 0


def read(books, u, i):
    """Between consecutive intakes, require a witness through the same contact."""
    local = books[u]
    sent = dict(local.after[i])
    witnesses = {reply(books, v, u, n) for v, n in local.blocks[i + 1]
                 if v in books and v in sent}
    witnesses.discard(0)
    assert len(witnesses) <= 1
    return next(iter(witnesses), 0)


def pair():
    rows = P["read"]()
    for trial in (0, 1):
        books = local_books(rows[False, trial, trial])
        u = P["CENTRE"]
        # The reader needs one additional contact beyond the direct neighbours.
        panel = {v: books[v] for v in R["region"](u, 2)}
        gaps = [read(panel, u, j) for j in range(39)]
        yield gaps


def survey():
    for path in (R["sample"]["FILE"], R["sample"]["EXTRA"]):
        for seed, _, pages in json.loads(gzip.decompress(path.read_bytes())):
            books = local_books(pages)
            counts = Counter()
            for u in sorted(R["region"](123594, 4)):
                for i in range(len(books[u].blocks) - 1):
                    result = read(books, u, i)
                    comparison = R["return_path"](books, u, i, 4)
                    span = (len(comparison) - 1)//2 if comparison else 0
                    counts[result, span] += 1
                    if result:
                        assert span == result
            yield seed, counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for row in pair():
        print(row)
    data = list(survey())
    for seed, counts in data:
        print(seed, counts)
    print(sum((c for _, c in data), Counter()))
