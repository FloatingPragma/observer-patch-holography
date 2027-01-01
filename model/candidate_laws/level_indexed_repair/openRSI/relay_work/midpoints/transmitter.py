"""One repeatable transmitter, six intake orders, no assumed uniform cadence."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import groupby, pairwise, permutations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent.parent
RELAY = run_path(str(HERE / "replies.py"))
ORDERS = tuple(permutations((10, 38, 40)))


def scan(row, words):
    books, receipts, payer = RELAY["parse"](row, words)
    order = [payer[node][0] for node in receipts[23]]
    anchor = [j for j, v in enumerate(order) if v == 40]
    gaps = tuple(y-x for x, y in pairwise(anchor))
    # Changes at 23 may only permute entries within one receipt run.
    blocks = []
    for incoming, indices in groupby(range(len(books[23])), lambda i: books[23][i] >= 3):
        if incoming:
            payers = [payer[23, i+1] for i in indices]
            assert [v for v, _ in payers] == [v for v in row if v in dict(payers)]
            assert 40 in dict(payers)
            blocks.append(tuple(sorted(payers)))
        else:
            blocks.append(bytes(books[23][i] for i in indices))
    assert sum(len(b) == 3 for b in blocks if isinstance(b, tuple)) == 1
    del books[23]
    return (books, blocks), gaps


def bound(columns, high):
    # Compare copies 1 and 3. Multiplication cancels their unknown scales.
    p = max(Fraction(a, b) for _, a, _, b, _, _ in columns)
    q = max(Fraction(b, a) for _, a, _, b, _, _ in columns)
    assert p == 3 and q == (3 if high else 2)
    square = 9 if high else 6
    # Squared lower limits for receipt periods, in the transmitter's unit.
    widths = (1,)*6 if high else (2, 2, 2, 3, 2, 2)
    for col in columns:
        lengths = [m*m*w for m, w in zip(col, widths, strict=True)]
        assert max(lengths) <= square * min(lengths)
    return square


def check():
    raw = decompress((HERE / "spans.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == RELAY["C"]["SHA"]
    cases = {}
    for row, n, first, cuts, words in json.loads(raw):
        key = (tuple(row), n, first)
        assert key not in cases
        cases[key] = scan(row, words)
    assert set(cases) == set(product(ORDERS, (0, 2, 17, 100), range(7)))
    totals = Counter()
    for n, first in product((0, 2, 17, 100), range(7)):
        items = [cases[row, n, first] for row in ORDERS]
        assert all(record == items[0][0] for record, _ in items)
        columns = list(zip(*(gaps for _, gaps in items), strict=True))
        assert len(columns) == 21 + 4*n
        totals[bound(columns, first >= 2)] += 1
    assert totals == {6: 8, 9: 20}
    print("28 six-way comparisons. Squared spreads", dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
