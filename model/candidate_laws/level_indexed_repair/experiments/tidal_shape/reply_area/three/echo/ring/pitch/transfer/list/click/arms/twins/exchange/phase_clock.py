"""Compare phase and timing by matching receipts at 38, 10, 23 and 19."""

from pathlib import Path
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import product
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE / "neighbour.py"))
Q, S, G, U = N["Q"], N["S"], N["G"], N["U"]
OUT = HERE / "phase_clock.json.gz"
SHA = "e00455b5d912dfb6435e8c9da8632d8edc9620d4342a3eb961ff626ca506c7a7"
FRESH = (3, 8, 12, 16)


def cases():
    # Reuse the active panel at the earlier shifts. Take both controls everywhere.
    for k in product((False, True), range(17), (0, 1), (0, 1), (131, 132, 0, 122)):
        if k[1] in FRESH or k[-1] in (0, 122):
            yield k


def records():
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == SHA
    rows = json.loads(data)
    assert len(rows) == 336 and [tuple(r[:5]) for r in rows] == list(cases())
    if "--native" in sys.argv:
        assert list(N["acquire"](cases())) == rows
    result = N["records"]()
    older = Q["records"]()
    for r in rows:
        k = tuple(r[:5])
        assert k not in result
        log, raw = r[8] or older[k][5:7]
        assert all(u != 38 for u, _, _ in log)
        result[k] = tuple(map(bytes.fromhex, raw)), r[5:8]
    assert len(result) == 544
    return result


def first_influence(books, paid, start, where=3):
    """Earliest local receipt downstream of one signed entry, by contact order."""
    first = list(map(len, books))
    first[where] = start
    changed = True
    while changed:
        changed = False
        for i, links in enumerate(paid):
            for j, u, z in links:
                if j >= first[i]:
                    break
                if z >= first[u]:
                    first[i] = j
                    changed = True
                    break
    return [
        sum(c >= 3 for c in w[: j + 1]) if j < len(w) else None
        for j, w in zip(first, books, strict=True)
    ]


def decode(reports):
    """Stop at the second reading after the first excess. No schedule input."""
    m = next(j for j, v in enumerate(reports, 1) if j % 3 == 0 and v > 2 * j)
    phase = 2 * m + 5 - reports[m + 1]
    assert phase in (0, 1) and m % 3 == 0
    return m, phase


def compare(panel):
    prefixes = {}
    for (pr, j, a, c, n), (books, readings) in panel.items():
        reports = readings[2][0]
        m, x = decode(reports)
        assert m == 30 + 3 * j and x == a ^ c
        assert reports[m + 40] == 2 * m + (82 - a if n else 83)
        assert not readings[0][0]
        # All four preparations agree through m+1 for this registration.
        before = books[3][: S["receipt"](books[3], m + 1)], reports[: m + 1]
        assert prefixes.setdefault((pr, j), before) == before
        if n == 131:
            late = panel[pr, j, a, c, 132]
            assert readings == late[1]
            for other, offset in ((0, 41), (122, 35)):
                other_books, other_marks = panel[pr, j, a, c, other]
                r = other_marks[2][0]
                assert reports[: m + offset - 1] == r[: m + offset - 1]
                assert reports[m + offset - 1] != r[m + offset - 1]
                end = S["receipt"](books[3], m + offset - 1)
                assert books[3][:end] == other_books[3][:end]
        # The forecast at 38, and the measurements available on this same trial.
        i = S["receipt"](books[3], m + 2) - 1
        u = S["receipt"](books[5], m + 3) - 1
        paid = G["ROUTES"](pr, books)
        later = first_influence(books, paid, i)
        assert (
            later[0] == 22 + 2 * j
            and later[5] in (m + 5, m + 6)
            and later[7] == 24 + 2 * j
        )
        assert first_influence(books, paid, u, 5)[3] > m + 2
        last, gap = S["gaps"](books[5][: u + 1], 10, True)[-1]
        assert gap == 1 + x
        assert first_influence(books, paid, last - 1, 5)[3] == m + 2 + x
        settled = S["sample"](books[5], 10, m + 24, check_rates=True)
        assert settled == 1 + 2 * x == 2 * gap - 1
        t = S["turns"](books[0])
        end = 43 + 2 * j
        assert t[end] - t[end - 1] == (1 + x if n == 131 else 2)
        # Waiting 59 advances the date even though it leaves the gap at two.
        assert t[end] == 88 + 4 * j - int(n == 122 or (n == 131 and x == 0))
        counts = N["counts"](pr, books)
        for entry, expected in N["forecast"](m).items():
            if entry > len(books[3]):
                assert j == 16 and entry == 245
                continue
            delta = int(n == 0 and entry == 2 * m + 81) - int(
                n == 122 and entry == 2 * m + 69
            )
            assert counts[entry] == expected + delta


ENTRIES = tuple(range(129, 226, 12)) + (233,)


def table(panel):
    active = [(k, b, v) for k, (b, v) in panel.items() if k[-1] in (131, 132)]
    assert len(active) == 272
    for idx in (0, 1):
        assert len({v[idx][1] for k, b, v in active}) == 1
    rows = {}
    for (p, s, a, c, n), b, v in active:
        counts = N["counts"](p, b)
        assert len(counts) == 80 and counts[3] == 2
        assert all(
            x < y for x, y in zip(list(counts.values()), list(counts.values())[1:])
        )
        assert rows.setdefault(s, counts) == counts
    assert set(rows) == set(range(17))
    for s in range(13):
        for delta, desired in (
            (0, (86, 92, 100, 106)),
            (2, (86, 94, 100, 106)),
            (4, (86, 94, 102, 106)),
        ):
            assert (
                tuple(rows[s + delta][j + 6 * s] - 4 * s for j in (129, 141, 153, 161))
                == desired
            )
        for delta, desired in ((0, (87, 92, 106)), (4, (87, 94, 106))):
            assert (
                tuple(rows[s + delta][j + 6 * s] - 4 * s for j in (131, 141, 161))
                == desired
            )
    for i in range(9):
        line = [rows[2 * i][j] for j in ENTRIES]
        assert (line[0], line[-1]) == (86, 154)
        assert [v - u for u, v in zip(line, line[1:])] == [
            8 - 2 * (r == 8) - 2 * (r == i) for r in range(9)
        ]
    return rows


def fractions(rows, R):
    right = left = Fraction(1)
    for i in range(9):
        marks = rows[2 * i]
        a, b = ENTRIES[i : i + 2]
        upper = (marks[b] - marks[a] + 1) * R
        if i < 5:
            lower = marks[ENTRIES[-1]] - marks[b] - 1
            right *= lower / (lower + upper)
        else:
            lower = marks[a] - marks[ENTRIES[0]] - 1
            left *= lower / (lower + upper)
    return left, right


def slacks(rows, n):
    # All upper minus lower endpoint differences are affine in n.
    turns = (8 * n + 17, n, 8 * n + 17, 6 * n + 12)
    t = [0]
    for k in range(160):
        t.append(t[-1] + turns[k % 4])
    previous = None
    for j in rows[0]:
        low, high = [], []
        for s in range(17):
            k = rows[s][j]
            origin = 8 * n + 17 - n * (s // 2) - s
            low.append(t[k] + origin)
            high.append(t[k + 1] + origin)
        twice_mid = max(low) + min(high)
        assert previous is None or previous < twice_mid
        previous = twice_mid
        for a, b in product(low, high):
            yield b - a


def audit():
    from collections import Counter

    # Count actual menus separately from distinct complete sets of signed books.
    original = Q["records"]()
    assert len({tuple(r[6]) for r in original.values()}) == 196
    assert len({tuple(r[6]) for r in original.values() if r[4] in (131, 132)}) == 84
    assert (
        len(
            {
                tuple(r[6])
                for r in original.values()
                if r[4] in (131, 132) and r[1] in Q["SHIFTS"]
            }
        )
        == 36
    )
    M = run_path(str(HERE / "middle.py"))
    limits = M["L"]["read"]()
    for name, lo, hi in (("restore", 82, 90), ("omit", 55, 60)):
        for group, tests in zip(limits, S["read"](name), strict=True):
            for base, row in zip(group, tests, strict=True):
                assert base[:3] == row[:3]
                common = size = 0
                for left, right in zip(base[4], row[4], strict=True):
                    x = bytes.fromhex(left)
                    y = bytes.fromhex(right)
                    common += next(
                        (i for i, (a, b) in enumerate(zip(x, y)) if a != b),
                        min(len(x), len(y)),
                    )
                    size += len(y)
                assert lo * size < 100 * common < hi * size
    # Use the count actually carried when a notice overshoots a threshold.
    directions = {}
    two = set()
    for _, _, _, sent, receipts, dates, high, marks, key, low in M["crossings"](
        range(71, 110)
    ):
        directions.setdefault(key, set()).update(
            i - r for i, r in zip(receipts, marks, strict=True)
        )
        if len(set(receipts)) == 3 and M["best"](sent, dates, low, high) >= 2:
            two.add(key[:-1])
    assert len(two) == 96
    ok = Counter(key[:-1] for key, ds in directions.items() if len(ds) == 1)
    assert len(ok) == 256 and set(ok.values()) == {1}


def check():
    audit()
    panel = records()
    compare(panel)
    rows = table(panel)
    left, right = fractions(rows, Fraction(28, 25))
    assert left + right > 1
    assert all(
        rows[2 * i + 2][j] - rows[2 * i][j] == 2 for i, j in enumerate(ENTRIES[1:-1])
    )
    pairs = list(zip(slacks(rows, 1), slacks(rows, 2), strict=True))
    assert (
        len(pairs) == 80 * 17 * 17
        and min(a for a, b in pairs) == 1
        and min(b - a for a, b in pairs) == 0
    )
    print(
        len(panel),
        "trials, 17 shifts, strict lower bounds on the two fractions",
        float(left),
        float(right),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
