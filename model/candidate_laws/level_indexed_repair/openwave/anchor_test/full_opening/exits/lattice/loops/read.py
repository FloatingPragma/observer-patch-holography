"""Squared two-transfer circulations on the two archived, matched tours."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "read.py"))
D, ARCS = L["D"], L["ARCS"]
N = len(ARCS)
assert N == 108
MASK = (1 << N) - 1
EDGES = sorted((a, b) for a, b in ARCS if a < b)
BITS = {e: 1 << i for i, e in enumerate(EDGES)}
EXAMPLE = (
    (1, 4, 17, 18, 11, 14, 13, 2, 7, 8, 25, 26, 37, 30, 19, 10),
    (6, 9, 24, 33, 20, 23, 12, 15, 28, 35, 22, 21),
)


def edge(x, y):
    return (x, y) if x < y else (y, x)


def tours():
    raw = decompress((HERE.parents[1] / "two.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "35e2fb7e0c7be86fed4d5c36f8bb280885b4b5b0d345cee66c6cf11f7a16927e"
    )
    rows = json.loads(raw)
    for seed, prep, prefix, extra in [(1744, [34, 37], 1, 10), (519, [33, 34], 5, 14)]:
        key, _, _, records = rows[seed - 384]
        assert key == seed
        probes = {tuple(t): page for t, _, [page] in records}
        pages = probes[tuple(prep)]
        assert pages == probes[tuple(reversed(prep))]
        books = {int(u): iter(bytes.fromhex(s)) for u, s in pages.items()}
        # Follow only the next signed issue from the holder of the one unit.
        u = 26
        path = []
        while True:
            op = next(books[u])
            assert 248 <= op <= 250
            v = D[u][op - 248]
            if v == 38:
                break
            assert next(books[v]) == 251 + sorted(D[v]).index(u)
            path.append((u, v))
            u = v
        assert all(next(p, None) is None for p in books.values())
        tour = path[prefix:]
        assert set(tour[:N]) == ARCS and tour[N:] == tour[:extra]
        yield seed, tour


def basis():
    # Root paths in a spanning tree, closed by one new edge apiece.
    paths = {0: 0}
    todo = [0]
    chords = set(EDGES)
    for u in todo:
        for v in D[u]:
            if v != 38 and v not in paths:
                e = edge(u, v)
                paths[v] = paths[u] ^ BITS[e]
                todo.append(v)
                chords.remove(e)
    assert len(todo) == 38 and len(chords) == 17
    return [paths[u] ^ paths[v] ^ BITS[u, v] for u, v in sorted(chords)]


def loops(tour):
    # At bit j the transfer j -> j+1 crosses the support. There is no
    # synthetic wrap. The repeated segment consists of actual payments.
    visits = defaultdict(int)
    reverse = 0
    for i, (u, v) in enumerate(tour):
        visits[edge(u, v)] |= 1 << i
        if i + 1 < len(tour) and tour[i + 1] == (v, u):
            reverse |= 1 << i
    masks = [(0, 0)]
    for cycle in basis():
        steps = sum(visits[e] for e in EDGES if cycle & BITS[e])
        block = [(x ^ cycle, y ^ steps) for x, y in masks]
        for support, hit in block:
            # One crossing gives Q=1. Two give Q=4 unless they reverse.
            yield support, hit ^ (hit >> 1), hit & (hit >> 1) & ~reverse
        masks.extend(block)


def count(x):
    return (x & MASK).bit_count()


def pairs(x, k):
    return count(x & (x >> k))


def moment(a, b, k):
    return (
        pairs(a, k) + 16 * pairs(b, k) + 4 * (count(a & (b >> k)) + count(b & (a >> k)))
    )


def failures(x):
    # Necessary reflection tests through lags 1, 2, 3 and 4.
    m = count(x)
    p, q = pairs(x, 1), pairs(x, 2)
    h0, h1, h2 = (N * v - m * m for v in (m, p, q))
    if h1 < 0:
        return 1
    t = count(x & (x >> 1) & (x >> 2))
    if (
        h0 * h2 < h1 * h1
        or m * t < p * p
        or (N - m) * (N - 3 * m + 2 * p + q - t) < (N - 2 * m + p) ** 2
    ):
        return 2
    if h1 * (N * pairs(x, 3) - m * m) < h2 * h2:
        return 3
    for width in (4, 5):
        # Reflection between or through the middle. Each outside half
        # is a two-bit word, read from the middle outwards.
        mask = (1 << width) - 1
        digits = Counter((x >> i) & mask for i in range(N))
        for word, n in digits.items():
            left = (word & 1) * 2 + ((word >> 1) & 1)
            right = word >> (width - 2)
            centre = (word & 4) if width == 5 else 0

            def entry(a, b):
                return digits[(a // 2) + 2 * (a % 2) + centre + (b << (width - 2))]

            if n != entry(right, left) or n * n > entry(left, left) * entry(
                right, right
            ):
                return width - 1
    raise AssertionError("Unexcluded reflection")


def check():
    # Strict sub-unit bounds on the integer differences of centred moments.
    assert 27 * 2**2 * 3**3 < 5**5 and 432 * 4**4 * 5**5 < 9**9
    directed = set(e for ring in EXAMPLE for e in pairwise(ring + ring[:1]))
    target = sum(BITS[edge(u, v)] for u, v in directed)
    assert len(directed) == 28
    for seed, tour in tours():
        end = len(tour) - N - 1
        cuts = Counter()
        failed = Counter()
        survivors = []
        for mask, a, b in loops(tour):
            assert 0 < count(a) and 0 < count(b) and count(a | b) < N
            # If Q itself passed as a positive contraction, its nonzero
            # lags would all coincide after the nine-lag integrality test.
            c = moment(a, b, 1)
            assert N * c < (count(a) + 4 * count(b)) ** 2 or any(
                moment(a, b, k) != c for k in range(2, end + 1)
            )
            for j, x in enumerate((a, b, a | b)):
                failed[failures(x)] += 1
                c = pairs(x, 1)
                if N * c < count(x) ** 2:
                    continue
                for k in range(2, end + 1):
                    if pairs(x, k) != c:
                        break
                    cuts[k] += 1
                else:
                    survivors.append((mask, j))
            if mask == target:
                # A separately oriented signed calculation on the surviving pair.
                sign = [
                    int((u, v) in directed) - int((v, u) in directed) for u, v in tour
                ]
                q = [(s + t) ** 2 for s, t in pairwise(sign)]
                assert q == [((a >> i) & 1) + 4 * ((b >> i) & 1) for i in range(len(q))]
                x = a | b
                values = [pairs(x, k) for k in range(end + 1)]
                if seed == 1744:
                    assert values == [66] + [42] * 9
                    triple = count(x & (x >> 1) & (x >> 2))
                    assert triple == 24 and 66 * triple < 42**2
                    words = Counter(
                        tuple(int(v > 0) for v in q[i : i + 4]) for i in range(N)
                    )
                    assert (words[1, 1, 0, 1], words[1, 0, 1, 1]) == (13, 14)
                else:
                    assert values[:3] == [65, 42, 39]
                print(seed, "example", values)
        assert survivors == ([(target, 2)] if seed == 1744 else [])
        assert sum(failed.values()) == 3 * (2**17 - 1)
        retained = [cuts[k] for k in range(5, end + 1)]
        assert retained == ([52, 12, 2, 1, 1] if seed == 1744 else [46, 11] + [0] * 7)
        print(
            seed,
            "unexcluded after lags 5 onward",
            retained,
            "first reflection failures",
            failed,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
