"""What changes when W compares returns using its own book?"""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "compare.py"))
A, B, C = "0", "1", "2"  # direct preparations


def sequences(trips):
    by_key = defaultdict(list)
    for (key, i, j), p in sorted(trips.items()):
        by_key[key].append((i, j, p))
    return by_key


def problems(books):
    grouped = defaultdict(set)
    for runs in books.values():
        for n, (i, j, p) in enumerate(runs, 1):
            # One empty grant and i-2 grants with one final nonreturn each.
            issue = n + i - 2
            grouped["grant"].add(((i, j), p))
            grouped["receipt"].add((n, p))
            grouped["book"].add((issue+n-1, p))
            grouped["issue"].add((issue, p))
            grouped["receipt-doors"].add(((n, p[1], p[-2]), p))
    for mode, rows in grouped.items():
        yield mode, sorted(rows), 2, None

    for left in (A, "blank"):
        rows = [(n, books[k][n-1][2]) for n in range(1, 96) for k in (left, B)]
        for memory in (2, 3, 4):
            yield f"{left}-{B}-receipt{memory}", rows, memory, None

    def by_pair(key):
        counts, result = Counter(), {}
        for _, _, p in books[key]:
            pair = p[1], p[-2]
            counts[pair] += 1
            result[pair, counts[pair]] = p
        return result

    left, right = by_pair(B), by_pair(C)
    common = sorted(left.keys() & right.keys())
    assert len(common) == 93
    rows = [(g, src[g]) for g in common for src in (left, right)]
    for memory in (2, 3):
        yield f"{B}-{C}-pair{memory}", rows, memory, None


def source(books):
    # Later arrivals are actual W credits. The grant label can differ.
    a, b = [books[A][n-1] for n in (78, 87)]
    c, d = [books[B][n-1] for n in (78, 87)]
    assert [(i, j, len(p)-1) for i, j, p in (a, b, c, d)] == [
        (67, 1, 6), (73, 1, 22), (66, 1, 58), (72, 1, 8),
    ]
    assert a[2][1] == b[2][1] and c[2][1] == d[2][1]
    assert a[2][-2] == c[2][-2] and b[2][-2] == d[2][-2]
    for memory in (1, 2, 3, 4):
        steps = LAB["steps"]
        left = steps(b[2], memory) + steps(c[2], memory)
        right = steps(a[2], memory) + steps(d[2], memory)
        assert left.total() - right.total() == 66
        assert (right <= left) == (memory <= 3)
    surplus = Counter(b[2][1:] + c[2][1:])
    surplus.subtract(a[2][1:] + d[2][1:])
    assert min(surplus.values()) >= 0 and len(+surplus) == 35
    assert surplus.total() == 66 and surplus[25] == 4
    return [p.count(25) for _, _, p in (a, b, c, d)]


def check(trips):
    books = sequences(trips)
    lines = (HERE / "source.txt").read_text(encoding="ascii").splitlines()
    result = {problem[0]: LAB["certify"](problem, line)
              for problem, line in zip(problems(books), lines, strict=True)}
    assert list(result.values()) == [
        0, Fraction(358, 9), 0, 25, 0, 33, 33, 0, 33, 33, 0, 14, 0,
    ]
    return source(books)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("B's receipt counts inside the four excursions", check(LAB["observed"]()))
