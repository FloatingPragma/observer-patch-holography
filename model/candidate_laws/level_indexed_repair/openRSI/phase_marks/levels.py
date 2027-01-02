"""How many levels describe the paired readings at 40 and 19?"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXCHANGE = (
    HERE.parents[1]
    / "experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange"
)
ARCHIVE = "ec18a8aff233b9000693c7115726907f520cc9f782abbc36331d8275f8f0aa44"
EXPANDED = "30251170b43298fcbcd99198dc8603ec7d034cbc3ab37ac8ed466e6fff42b2b5"
INPUTS = ((1, 0), (0, 1), (1, 1), (1, -1))
COARSE = (("10", "11"), ("00", "01"), ("00", "10"), ("01", "11"))
FIRST = (("40", "41"), ("30", "51"), ("30", "40"), ("31", "41"))
BOTH = (("430", "431"), ("330", "531"), ("330", "440"), ("331", "441"))


def read():
    source = run_path(str(EXCHANGE / "two_readings.py"))
    assert sha256(source["ARCHIVE"].read_bytes()).hexdigest() == ARCHIVE
    assert source["DIGEST"] == EXPANDED
    records = source["records"]()  # Also verifies the expanded digest and case list.
    groups = defaultdict(list)
    blanks = 0
    for record in records:
        p, s, a, _, e, f = record[:6]
        A, B, P, Z = source["read"](record)
        if (e, f) == source["CONTROL"]:
            assert (A, B, P, Z) == (1, 0, 1, 0)
            blanks += 1
            continue
        if (e, f) in source["BOTH"]:
            j = f - 118
        else:
            pairs = source["UPPER"] if A else source["LOWER"]
            j = pairs.index((e, f))
        k = 42 + 2 * s
        report = record[9][0]  # 40's stream of receipt counts from 19
        d, t = k - report[k - 2], k - report[k - 1]
        assert P == int(d == 4) and Z in (0, 1)
        groups[p, s, a, j, A, B].append((f"{P}{Z}", f"{d}{Z}", f"{d}{t}{Z}"))
    assert len(records) == 288 and blanks == 32 and len(groups) == 128
    for controls in product((False, True), (0, 4, 10, 17), (0, 1), (0, 1)):
        rows = [groups[controls + prep] for prep in INPUTS]
        assert all(len(v) == 2 for v in rows)
        for level, expected in enumerate((COARSE, FIRST, BOTH)):
            table = tuple(tuple(sorted(t[level] for t in v)) for v in rows)
            assert table == expected
    print(len(records), "records,", blanks, "controls,", len(groups), "balanced pairs")


def menu(table, first, second, levels):
    # For each of two independent fair-seed values there are <= levels messages.
    assert all(len(set(out)) <= levels for out in (first, second))
    assert all(
        sorted(row) == sorted((a, b))
        for row, a, b in zip(table, first, second, strict=True)
    )


def distance(a, b):
    def row(x, y):
        return sum(abs(x.count(i) - y.count(i)) for i in set(x + y))

    # Two equally weighted entries per row, TV uses half the L1 distance.
    return F(sum(row(x, y) for x, y in zip(a, b, strict=True)), 16)


def witnesses():
    for table, weight in zip((COARSE, FIRST, BOTH), (4, 5, 7), strict=True):
        counts = Counter(t for row in table for t in row)
        assert len(counts) == weight and all(x != y for x, y in table)
        # Sum of column maxima is weight / 2.
        assert sum(max(F(row.count(y), 2) for row in table) for y in counts) == F(
            weight, 2
        )
    assert [x for x, n in Counter(t for row in BOTH for t in row).items() if n > 1] == [
        "330"
    ]
    menu(COARSE, ("11", "00", "00", "11"), ("10", "01", "10", "01"), 2)
    menu(FIRST, ("40", "30", "30", "31"), ("41", "51", "40", "41"), 3)
    # Move only one of the two lower-only entries to attain the error bounds.
    relaxed = FIRST[:1] + (("30", "31"),) + FIRST[2:]
    menu(relaxed, ("41", "30", "30", "41"), ("40", "31", "40", "31"), 2)
    assert distance(FIRST, relaxed) == F(1, 8)
    relaxed = BOTH[:1] + (BOTH[2],) + BOTH[2:]
    assert len(set(relaxed)) == 3 and distance(BOTH, relaxed) == F(1, 8)

    # The three-dimensional compression uses unit differences in the sum-zero plane.
    for row in COARSE:
        v = [int(y == row[0]) - int(y == row[1]) for y in ("00", "01", "10", "11")]
        assert sum(v) == 0 and sum(x * x for x in v) == 2
    # Four positive cells with no two in one all-positive rectangle.
    cells = ("10", "01", "00", "11")
    for i, j in product(range(4), repeat=2):
        assert cells[i] in COARSE[i]
        assert i == j or cells[j] not in COARSE[i] or cells[i] not in COARSE[j]

    # Robust lower bounds use two disjoint blocks (sizes 2+1 and 2+2).
    for data, rows, cols in (
        (COARSE, (1, 2, 3), ("00", "10", "11")),
        (FIRST, (2, 1, 0, 3), ("30", "51", "41", "31")),
    ):
        for i, j in product(range(len(rows)), repeat=2):
            expected = int(i == j or (i % 2 and i == j + 1))
            assert data[rows[i]].count(cols[j]) == expected
    e = F(1, 9)
    assert (F(1, 2) - 2 * e) ** 2 > e * (F(1, 2) + e)
    print("Fixed quantum 3/4/4, fixed classical 4/4/4, shared seed 2/3/4")


def check():
    read()
    witnesses()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
