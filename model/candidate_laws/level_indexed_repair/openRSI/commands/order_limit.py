"""Controls on the full 42 measured reports."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

REPLAY = run_path(str(Path(__file__).with_name("orders.py")))
PORTS = REPLAY["PORTS"]
LAB = REPLAY["LAB"]
M = range(7)
L = tuple(tuple(3 * (i == j) - (i in PORTS[j]) for j in M) for i in M)


def minor(A, i, j):
    return tuple(row[:j] + row[j + 1 :] for row in A[:i] + A[i + 1 :])


@cache
def det(A):
    if not A:
        return 1
    return sum((-1) ** j * v * det(minor(A, 0, j)) for j, v in enumerate(A[0]) if v)


D = det(L)
ADJ = tuple(tuple((-1) ** (i + j) * det(minor(L, j, i)) for j in M) for i in M)


def solve(vector):
    return tuple(sum(i * j for i, j in zip(row, vector)) for row in ADJ)


def residue(report):
    n, d = report
    x = list(n)
    for i in M:
        for j in PORTS[i][: d[i]]:
            x[i] += 1
            if j < 7:
                x[j] -= 1
    return tuple(v % D for v in solve(x))


def leq(a, b):
    n, d = a
    h, e = b
    r = [(i - j) % 3 for i, j in zip(e, d)]
    x = [n[i] - h[i] - r[i] for i in M]
    for i in M:
        for j in (PORTS[i] * 2)[d[i] : d[i] + r[i]]:
            if j < 7:
                x[j] += 1
    cycles = solve(x)
    assert all(v % D == 0 for v in cycles)
    return min(cycles) >= 0


def reports():
    _, _, rings, chart, _ = LAB["LAYOUT"](5)
    sites = rings[1][:7]
    origin = [
        next(chart[u][0].index(v) for v in sites if v in chart[u][0]) for u in sites
    ]
    states = set()
    analyzer = run_path(str(Path(__file__).with_name("orders_read.py")))["analyze"]
    late_misses = 0
    for amounts, doors, pages, _, offers in LAB["load"]("aliases"):
        n, d = [], []
        for u, o in zip(sites, origin, strict=True):
            bid = offers[str(u)]
            n.append(12 - LAB["BILL"](u, chart, bid))
            d.append((bytes.fromhex(bid[1][str(u)])[0] % 8 - o) % 3)
        report = tuple(n), tuple(d)
        states.add(report)
        # Compare the earlier passive S3 cut to the seven measured S5 quotes.
        port, data = LAB["passive"](chart, rings[1], pages, 22)
        assert port == PORTS and data == REPLAY["PERIOD"] * 5 + REPLAY["PERIOD"][:2]
        q = (
            tuple(0 if i % 2 else amounts[i // 2] for i in M),
            tuple((k - o) % 3 for k, o in zip(doors, origin, strict=True)),
        )
        for j, (received, expected) in enumerate(data[:20], 1):
            q, sent = LAB["INV"]["step"](PORTS, q, received)
            assert sent == expected
            if j in (12, 20):
                assert q == report
        word = tuple(v[0] - 1 for v in quote_word(report))
        raw = bytes(k % 8 for k in bytes.fromhex(pages[str(sites[0])]))

        def following(start):
            return tuple(
                bit
                for i in (start, start + 1)
                for bit in analyzer(raw, chart[sites[0]][1], sites[1], 2045, 1941, i)
            )

        assert following(4) == word
        late = following(6)
        assert late[:3] == word[:3]
        late_misses += late != word
    assert late_misses == 15
    predicted = LAB["INV"]["spectrum"](
        PORTS,
        tuple(
            (n, frozenset(s)) for n, s in (REPLAY["PERIOD"] * 2 + REPLAY["PERIOD"][:2])
        ),
    )
    assert states == set().union(*predicted.values())
    return states


def quote_word(s):
    word = []
    for _ in range(2):
        for arrivals, expected in REPLAY["PERIOD"]:
            s, out = LAB["INV"]["step"](PORTS, s, arrivals)
            assert out == expected
            if arrivals[0]:
                word.append(s[0][::2])
    return tuple(word)


def check():
    assert D == 816
    assert all(
        sum(ADJ[i][k] * L[k][j] for k in M) == D * (i == j)
        for i, j in product(M, repeat=2)
    )
    table = defaultdict(set)
    for a in reports():
        table[residue(a)].add(a)
    sizes = Counter(map(len, table.values()))
    assert sizes == {1: 14, 2: 5, 3: 3, 4: 1, 5: 1}
    base = next(iter(table))
    for key in table:
        v = tuple(i - j for i, j in zip(key, base))
        translated = {tuple((i + j) % D for i, j in zip(r, v)) for r in table}
        assert (translated == set(table)) == (key == base)
    # No three reports of one residue are mutually incomparable.
    for group in table.values():
        for three in combinations(group, 3):
            assert any(leq(a, b) or leq(b, a) for a, b in combinations(three, 2))
    result = []
    for obs in (lambda s: tuple(v[0] for v in quote_word(s)), quote_word):
        support = defaultdict(set)
        for key, group in table.items():
            for a in group:
                support[obs(a)].add(key)
        classes = Counter(map(frozenset, support.values()))
        result.append((len(support), sorted(classes.values())))
    assert result == [(4, [1, 1, 2]), (7, [1, 1, 1, 1, 1, 2])]
    return sizes, result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(check())
