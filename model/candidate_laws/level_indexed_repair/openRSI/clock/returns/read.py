"""Seed 1486. Use the signed payment orders, with no assigned event dates."""

from collections import Counter
from fractions import Fraction as Q
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FIVE = run_path(str(HERE.parents[1] / "phase_marks/five.py"))
T, C, U = (FIVE[name] for name in ("T", "C", "U"))
decode = run_path(str(FIVE["EX"] / "ties.py"))["read"]


def groups(book, grants, site):
    """Take maximal strings of receipts, then of issues, at 8 or 21."""
    paid = {i: n for u, i, n in grants if u == site}
    assert len(paid) == sum(1 for u, _, _ in grants if u == site)
    pos, balance = 0, 1
    ins, outs = [], []
    for arriving, seq in groupby(book, lambda v: v > 0):
        part = tuple(map(abs, seq))
        pos += len(part)
        assert len(set(part)) == len(part) <= 3
        if arriving:
            assert balance == 1
            balance += len(part) + paid.pop(pos, 0)
            ins.append(part)
        else:
            assert balance == 1 + len(part)
            balance = 1
            outs.append(part)
    assert not paid and len(ins) == len(outs)
    return ins, outs


def occurrences(sequence, station):
    return [i for i, group in enumerate(sequence, 1) if station in group]


def loops(arms, turn):
    # Each 19 -> 8 payment is the last of a triple. A block at 8 has that
    # triple number. Number 21's blocks separately, then join by occurrence.
    (recv8, send8), (recv21, send21) = arms
    assert len(recv8) == 200 and all(19 in g for g in recv8)
    source = dict(zip(occurrences(recv21, 8), occurrences(send8, 21), strict=True))
    back = dict(zip(occurrences(recv8, 21), occurrences(send21, 8), strict=True))
    at = [-13, -9, -5, -2, 2]
    replies = [back[turn + i] for i in at]
    for a, b, expected in zip(
        replies[:-1],
        replies[1:],
        [(-12, -10), (-8, -6), (-5, -3), (-1, 1)],
        strict=True,
    ):
        assert b == a + 2
        assert (source[a + 1] - turn, source[b] - turn) == expected


def onward(books, k, turn, path):
    """Take the next payment at each stop after K, ending at 23."""
    pos = [i for i, x in enumerate(books[19]) if x == 8][k - 1]
    assert books[19][:pos].count(-8) == turn
    for a, b in zip(path[:-1], path[1:], strict=True):
        i = books[a].index(-b, pos + 1)
        ordinal = books[a][:i].count(-b)
        pos = [j for j, x in enumerate(books[b]) if x == a][ordinal]
    # Return the rank on the last link and how many 40 payments already arrived.
    return ordinal, books[23][:pos].count(40)


def pair(ordinary, reversed_row, orders):
    assert ordinary[0] is False and reversed_row[0] is True
    assert ordinary[1:6] == reversed_row[1:6]
    s = ordinary[1]
    k, turn = 42 + 2 * s, 82 + 4 * s
    samples = []
    for row in (ordinary, reversed_row):
        tag = FIVE["measure"](row)[0]
        books = decode(row)
        arm = tuple(groups(books[u], row[6], u) for u in (8, 21))
        loops(arm, turn)
        raw = tuple(map(bytes.fromhex, row[7]))
        T["D"]["verify_log"](row[6], raw, orders(*row[1:6]))
        assert C["G"]["REPORTS"](row[0], raw) == [row[9][0], row[8][0]]
        for u, leaf in ((19, 8), (40, 23)):
            issues = tuple(x for x in books[u] if x < 0)
            assert issues == (-42, -42, -leaf) * 200
            assert not any(h == u for h, _, _ in row[6])
        via38 = onward(books, k, turn, (19, 8, 21, 38, 23))
        via10 = onward(books, k, turn, (19, 8, 3, 10, 23))
        samples.append((tag, arm, via38, via10))
    (z, a, (i, m), (k1, m1)), (other, b, (j, n), (k2, n1)) = samples
    assert z == other
    for (x, y), (rx, ry) in zip(a, b, strict=True):
        assert y == ry and [g[::-1] for g in x] == rx
    assert i == j and n == m + 1 and n - turn in (3, 4)
    assert k1 == k2 and n1 == m1 + 1 and n1 - turn in (3, 4)
    return z, n - turn, n1 - turn


def controls():
    # Hold the recovered period at one. A shortened first interval can be
    # hidden by recovery. A new net increase at the second return cannot.
    def trace(w, s1, s2):
        recovery21 = Q(3, 2)
        return s2 == max(s1 + 1, w + 1, recovery21, 2 * recovery21 - 2)

    assert trace(1, 1, 2) and trace(1, Q(3, 4), 2)
    assert not trace(Q(1, 2), Q(3, 4), 2)
    assert trace(1, Q(5, 4), Q(9, 4))
    assert not trace(1, Q(5, 4), Q(5, 2))

    # Four contributions to the final return, with unit flights.
    def last(e):
        x = [Q(2)]
        for i in (1, 2, 3):
            x.append(max(4 * i + 2, x[-1] + 4 + e))
        y1 = max(x[1] + 2, 4)
        return max(x[3] + 2 + e, y1 + 4)

    for e in (Q(0), Q(1, 100), Q(1, 2)):
        assert last(e) == 16 + 4 * e

    # Three terms at the last 21 return relative to the T-2 anchor.
    assert (4 * 3 + 4, 4 + 4 + 4, 2 * 4) == (16, 12, 8)
    # Sample the angle proof with rational projections, using 2/7
    # as a strict lower bound for 1 - 1/sqrt(2).
    c = Q(2, 7)
    assert 2 * (1 - c) ** 2 > 1
    for a, b, h in (
        (1, 0, 1),
        (0, 1, 1),
        (0, 0, 1),
        (3, 4, 5),
        (-4, 3, 5),
        (20, 21, 29),
        (119, 120, 169),
    ):
        x, y = Q(a, h), Q(b, h)
        assert x * x + y * y <= 1
        d = x - y
        for gamma in (Q(1, 2), Q(2, 3), Q(99, 100)):
            loss = (1 - gamma) * (1 - x)
            gaps = [
                (D + slack) / gamma - D
                for D, slack in ((d, loss), (-d, 0))
                if D + slack >= 0
            ]
            assert max(gaps) >= (1 - gamma) ** 2 * c / gamma


def main():
    outcomes = Counter()
    opposite = Counter()
    matched = Counter()
    for rows, orders in (
        (T["records"](), T["plan"]),
        (C["records"](), T["plan"]),
        (U["records"](T), U["H"]["orders"]),
    ):
        lookup = {tuple(r[:6]): r for r in rows}
        assert len(lookup) == len(rows)
        for key, r in lookup.items():
            priority, shift, route, command, n, bits = key
            if route == command and bits.startswith("1"):
                blank = "0" + bits[1:]
                if (*key[:5], blank) not in lookup:
                    assert bits == "100"
                    blank = "011"
                controls_here = {
                    "blank": lookup[(*key[:5], blank)],
                    "opposite": lookup[priority, shift, route, 1 - command, n, bits],
                }
                assert FIVE["measure"](r)[0] == 1
                books = decode(r)
                for name, control in controls_here.items():
                    assert FIVE["measure"](control)[0] == 0
                    ref = decode(control)
                    for station in (8, 21):
                        assert books[station] == ref[station]
                        assert [e for e in r[6] if e[0] == station] == [
                            e for e in control[6] if e[0] == station
                        ]
                    matched[name, priority] += 1
            if not key[0]:
                z, via38, via10 = pair(r, lookup[(True, *key[1:])], orders)
                outcomes[z, via38] += 1
                opposite[via10] += 1
    assert outcomes == {(1, 3): 32, (1, 4): 56, (0, 3): 96, (0, 4): 168}
    assert matched == {
        (name, rev): 88 for name in ("blank", "opposite") for rev in (False, True)
    }
    print("Matched 8 and 21 books and grants", dict(sorted(matched.items())))
    assert opposite == {3: 96, 4: 256}
    print("Opposite arm at 23 by offset", dict(sorted(opposite.items())))
    controls()
    print("352 priority pairs. At 23 by tag and offset", dict(sorted(outcomes.items())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
