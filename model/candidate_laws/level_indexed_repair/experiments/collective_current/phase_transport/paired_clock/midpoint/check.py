"""Same operations, quantum positions and clock marks. Four datings of three issues."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

BASE = run_path(str(Path(__file__).resolve().parent.parent / "period_bounds/check.py"))
LAB = BASE["PATTERN"]["LAB"]
A, B, C = (BASE[x] for x in "ABC")
GAP = 10000
P = 12
SLOTS = 48
LATE = 4800
FLOOR = 815
U = BASE["U"]
ISSUES = (6, 30, 54)


def label(q, x):
    return (0 if x in (A, B, C) else q, x)


def ledger(books):
    send, receive, ranks = {}, {}, {}
    for x, word in books.items():
        seen = Counter()
        credit = rank = 0
        for j, op in enumerate(word, 1):
            peer = LAB["LAB"]["step"](x, op % 3)
            seen[op] += 1
            if op < 3:
                rank += 1
                if peer in books:
                    send[x, peer, seen[op]] = (x, j)
            else:
                credit += 1
                rank = 0
                if peer in books:
                    receive[peer, x, seen[op]] = (x, j)
            ranks[x, j] = (credit, rank)
    assert set(send) == set(receive)
    return ranks, {entry: receive[ticket] for ticket, entry in send.items()}


def delays(q, ranks, directed):
    for (x, i), (y, j) in directed.items():
        if x == B:
            credit, rank = ranks[x, i]
            assert credit > 0 and 1 <= rank <= 3
            yield (
                (label(q, B), credit, label(q, y), ranks[y, j][0]),
                100 * rank + (LATE if rank == 3 else 0),
            )


def verify():
    panels, edges, slack = {}, set(), {}
    for (level, rot, desc, j, q), books, marks in LAB["records"](True):
        if level != 202 or q not in BASE["MASKS"]:
            continue
        assert rot == 1 and desc and j == 4 and len(books) == 85
        ranks, directed = ledger(books)
        panels[q] = books, marks, ranks, directed
        edges.update(
            (label(q, x), i, label(q, y), k)
            for x, i, y, k in BASE["comparisons"](books, marks)
        )
        for edge, margin in delays(q, ranks, directed):
            slack[edge] = max(slack.get(edge, 0), margin)
    assert set(panels) == set(BASE["MASKS"]) and slack.keys() <= edges
    periods = dict.fromkeys({x for x, _, _, _ in edges}, P * GAP)
    rates = {(0, x): (GAP,) * P for x in (A, B, C)}
    # Impose a common transit floor. In the second assignment release
    # the 48 extra steps only for the three payments to U on mask 28.
    margins = {e: FLOOR + slack.get(e, 0) for e in edges if e[0] != e[2]}
    short = margins.copy()
    for k in range(3):
        e = (label(28, B), 3 + 12 * k, label(28, U), 1 + 12 * k)
        assert short[e] == FLOOR + 300 + LATE
        short[e] -= LATE
    dates = BASE["witness"](edges, periods, True, rates, margins)
    early = BASE["witness"](edges, periods, True, rates, short)
    assert all(dates[key] == early[key] for key in dates if key[0][0] != 28)
    choices = ((dates, ()), (dates, (54,)), (dates, ISSUES), (early, ()))
    result = {}
    table = {}
    for q, (books, marks, ranks, directed) in panels.items():

        def receipt(x, i):
            cycle, phase = divmod(i - 1, P)
            return dates[label(q, x), phase] + cycle * P * GAP

        # A positive spacer of 1 before the earliest addressed delivery
        # suffices for every other issue block. Scale up to stay integral.
        def assign(x, j):
            c, r = ranks[x, j]
            if x == B:
                delay = 100 * r + LATE * int(q == 28 and j in late)
                return 4 * (receipt(x, c) + delay)
            if c == 0:
                return -4 * GAP + r
            return 4 * receipt(x, c) + r

        times = []
        for dates, late in choices:
            t = {entry: assign(*entry) for entry in ranks}
            assert all(
                t[x, j] < t[x, j + 1]
                for x, w in books.items()
                for j in range(1, len(w))
            )
            assert all(
                t[received] - t[issue] > 4 * FLOOR
                for issue, received in directed.items()
            )
            assert all(
                receipt(pair[1 - i][0], k) < receipt(x, j)
                for pair in marks
                for i, (x, _, ms) in enumerate(pair)
                for j, k in enumerate(ms, 1)
                if k > 0
            )
            times.append(t)
        assert {e for e in ranks if times[0][e] != times[1][e]} == (
            {(B, 54)} if q == 28 else set()
        )

        shifted = {(B, i) for i in ISSUES} if q == 28 else set()
        assert {e for e in ranks if times[0][e] != times[2][e]} == shifted
        if q != 28:
            assert times[0] == times[3]
        else:
            assert all(times[0][e] == times[3][e] for e in ranks if e[0] in (A, B, C))
            for k, j in enumerate(ISSUES):
                assert ranks[B, j] == (3 + 12 * k, 3)
                delivery = directed[B, j]
                assert delivery[0] == U and ranks[delivery] == (1 + 12 * k, 0)
                flights = tuple(Fraction(t[delivery] - t[B, j], 4 * GAP) for t in times)
                assert flights[2] == flights[3] == Fraction(816, GAP)
                assert flights[0] == flights[2] + Fraction(48, 100)
                assert flights[1] == flights[2 if j == 54 else 0]
                result["matched flight"] = flights[2]

        # The starting pointer position rotates by multiples of 12 slots.
        shift = {19: 0, 22: -12, 25: 12, 28: 24}[q]
        for j, op in enumerate(books[B], 1):
            c, r = ranks[B, j]
            target = (4 * (c - 1) + r + shift) % SLOTS
            for t in times:
                n, rem = divmod(t[B, j] - t[B, 1], 4 * 100)
                assert rem == 0 and (n + shift) % SLOTS == target
            assert table.setdefault(target, op) == op
        if q == 19:
            y, z, v = (-1, -1), (-2, -1), BASE["V"]
            # Source operation, credit and issue rank, receiving credit.
            for x, j, c, r, dest, count in (
                (B, 5, 3, 1, z, 4),
                (B, 18, 9, 3, U, 8),
                (A, 8, 3, 3, y, 4),
                (y, 8, 4, 1, z, 2),
                (U, 18, 9, 1, v, 8),
                (v, 17, 9, 1, A, 9),
            ):
                assert ranks[x, j] == (c, r)
                arrival = directed[x, j]
                assert arrival[0] == dest and ranks[arrival] == (count, 0)
            for t in times:

                def flight(x, j):
                    return t[directed[x, j]] - t[x, j]

                others = (
                    flight(A, 8)
                    + flight(y, 8)
                    + flight(B, 18)
                    + flight(U, 18)
                    + flight(v, 17)
                )
                assert flight(B, 5) > others + 4 * (GAP // 50)
        if q == 28:
            assert ranks[B, 54] == (27, 3) and ranks[B, 55] == (28, 0)
            assert marks[1][1][2][26] == 21
            result["fractions"] = tuple(
                Fraction(t[B, 54] - t[B, 51], t[B, 55] - t[B, 51]) for t in times[:2]
            )
            assert result["fractions"] == (Fraction(3, 100), Fraction(51, 100))
        result[q] = len(ranks), len(directed)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
