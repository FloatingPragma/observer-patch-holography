"""Verify the local clocks, all contacts, and the first-mark dimension test."""

from collections import Counter, defaultdict
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CREW = N, W, P, Z = 33358336, 32670721, 33363969, 33358343
BASE = (2, 0, 2, 2)
START = {"00": (1, 0, 2, 0), "01": (1, 0, 0, 2), "10": (2, 0, 2, 0), "11": (2, 0, 0, 2)}
ORDERS = sorted({"".join(order) for order in permutations("NNPPP")})
A, X = "NPPPN", "PPNNP"


def replay(chart, offsets, order):
    """One surplus per release, hence exactly one possible next payment."""
    stock, doors = Counter(CREW), Counter()
    for u, k, base in zip(CREW, offsets, BASE, strict=True):
        doors[u] = (k + base) % 3
    books, credits = defaultdict(bytearray), Counter()
    marks, counts = [], []
    first = None
    for grant in order:
        u = {"N": N, "P": P}[grant]
        stock[u] += 1
        while stock[u] > 1:
            assert stock[u] == 2
            k = doors[u]
            v = chart[str(u)][0][k]
            incoming = chart[str(v)][1].index(u)
            books[u].append(k)
            books[v].append(3 + incoming)
            credits[v] += 1
            if v == W:
                assert u == N and incoming == 2
                if first is None:
                    first = next(op for op in books[N] if op < 3)
                marks.append(credits[N])
            doors[u] = (k + 1) % 3
            stock[u] -= 1
            stock[v] += 1
            u = v
        counts.append([credits[N], credits[W]])
    return dict(
        books={str(u): b.hex() for u, b in books.items()},
        marks=marks,
        first=first,
        counts=counts,
    )


def event(table, order, mark):
    """Probabilities on fair mixtures A0,A1,X0,X1, in that order."""
    return tuple(
        Fraction(
            sum(table[order][label] == mark for label in START if label[i] == bit), 2
        )
        for i, bit in product(range(2), "01")
    )


def audit(data):
    runs = data["runs"]
    assert runs.keys() == START.keys()
    table = {order: {} for order in ORDERS}
    for label, offsets in START.items():
        assert sorted(runs[label]) == ORDERS
        totals = set()
        for order in ORDERS:
            row = runs[label][order]
            assert row == replay(data["chart"], offsets, order)
            assert bytes.fromhex(row["books"][str(W)]) == bytes([5, 0, 5, 1])
            m, n = row["marks"]
            table[order][label] = m
            totals.add(
                tuple(
                    sorted(
                        (u, tuple(sorted(bytes.fromhex(v))))
                        for u, v in row["books"].items()
                    )
                )
            )
            if order == X:
                # Two independent ways to read both settings locally.
                assert f"{4 - n}{2 - m}" == f"{row['first']}{2 - m}" == label
        assert len(totals) == 1
    half = Fraction(1, 2)
    assert event(table, A, 2) == (1, 0, half, half)
    assert event(table, X, 2) == (half, half, 1, 0)
    assert event(table, "NPNPP", 2) == (half, 0, half, 0)
    assert event(table, "NNPPP", 0) == (0, half, 0, half)
    assert len({tuple(row.values()) for row in table.values()}) == 5
    return table


def check():
    raw = decompress((HERE / "records.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "fecc40f5802fd93b2c35e0c3a9e75b4253df8ef0a97ba816d823db226ee00cdf"
    )
    return audit(json.loads(raw))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for order, row in check().items():
        print(order, *(row[key] for key in START))
