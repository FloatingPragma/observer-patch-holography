"""Exact certificates for the three receipt clocks in BANDS.md."""

from collections import deque
from hashlib import sha256
from itertools import combinations, pairwise
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().with_name("ratios.py")))
READERS = (5, 44, 46)
U = 500
B = ((44, 150), (5, 254), (5, 255), (46, 188), (46, 189), (44, 151))
MOVED_A = (
    (44, 148),
    (46, 184),
    (46, 187),
    (5, 256),
    (5, 257),
    (5, 258),
    (44, 151),
    (44, 152),
    (46, 188),
    (46, 189),
    (46, 190),
    (5, 259),
)


def greater(a, b, d):
    """Compare two integer pairs in Z[sqrt(d)] exactly."""
    x, y = a[0] - b[0], a[1] - b[1]
    if x * y >= 0:
        return x > 0 or y > 0
    return x * x > d * y * y if x > 0 else x * x < d * y * y


def certificates(moved_a):
    # (radicand, minimum causal increment, band at 5 and 46, band at 44).
    # K0 rows in fifteenths, K1 in thirds. The last row is an integer
    # perturbation. In every row the first gap at each floor is required.
    outer = ((15, 0), (15, 10))
    if moved_a:
        yield 6, 0, outer, ((-15, 10), (25, 0))
        yield 3, 0, ((3, 0), (3, 3)), ((-3, 3), (5, 0))
    else:
        yield 6, 0, outer, ((-18, 12), (30, 0))
        yield 6, 0, outer, ((10, 0), (30, 0))
    free = ((U, 0), None)
    yield 6, 1, free, free


def solve(edges, d):
    dates = dict.fromkeys(edges, (0, 0))
    queue = deque(edges)
    pending = set(edges)
    steps = 0
    while queue:
        key = queue.popleft()
        pending.remove(key)
        steps += 1
        assert steps < 500_000
        x, y = dates[key]
        for dest, a, b in edges[key]:
            candidate = (x + a, y + b)
            if greater(candidate, dates[dest], d):
                dates[dest] = candidate
                if dest not in pending:
                    pending.add(dest)
                    queue.append(dest)
    return dates


def difference(dates, p, q):
    return dates[q][0] - dates[p][0], dates[q][1] - dates[p][1]


def check(pred, books, d, increment, outer, middle):
    bands = {5: outer, 44: middle, 46: outer}
    edges = {k: [] for k in pred}
    for dest, parents in pred.items():
        for p in parents:
            edges[p].append((dest, increment, 0))
    for reader, book in books.items():
        lo, hi = bands[reader]
        for j, (p, q) in enumerate(pairwise(book)):
            edges[p].append((q, *lo))
            upper = hi if j else lo
            if upper is not None:
                edges[q].append((p, -upper[0], -upper[1]))
    dates = solve(edges, d)

    # Independently check each original comparison and every interval.
    for q, parents in pred.items():
        for p in parents:
            assert not greater((increment, 0), difference(dates, p, q), d)
    largest = 0
    for reader, book in books.items():
        lo, hi = bands[reader]
        assert difference(dates, book[0], book[1]) == lo
        for p, q in pairwise(book):
            gap = difference(dates, p, q)
            assert not greater(lo, gap, d)
            if hi is not None:
                assert not greater(gap, hi, d)
            else:
                assert gap[1] == 0
                largest = max(largest, gap[0])
    return largest


def main():
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        path = R["LOOPS"] / (name + ".json.gz")
        assert sha256(path.read_bytes()).hexdigest() == digest
    panels = list(map(R["read"], R["H"]["panels"]()))
    assert sum(len(data[1]) for data in panels) == 78_080
    for data, chain in ((panels[1], B), (panels[2], MOVED_A)):
        assert R["induced"](data, chain) == set(combinations(chain, 2))

    counts = []
    largest = 0
    for i, (_, pred, _, receipt) in enumerate(panels):
        books = {}
        for reader in READERS:
            credits = sorted(c for v, c in receipt if v == reader)
            assert all(b == a + 1 for a, b in pairwise(credits))
            books[reader] = [receipt[reader, c] for c in credits]
        counts.append(sum(map(len, books.values())))
        for row in certificates(i in (2, 6)):
            largest = max(largest, check(pred, books, *row))
    assert counts == [291, 291, 295, 292] * 2
    assert sum(counts) - len(READERS) * len(panels) == 2314
    assert U <= largest <= 2600
    print("78080 entries | 2314 receipt gaps | both enclosure chains")
    print("16 weak endpoints | 8 strict perturbations | all first gaps attain floors")
    print("Strict perturbations, gap minimum", U, "maximum", largest)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
