"""Reversible service on two later answers at U. No new native acquisition."""

from itertools import groupby, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(
    str(
        HERE.parents[1]
        / "experiments/collective_current/phase_transport/half_rate/independent_time"
        / "rim.py"
    )
)
INV = LAB["INV"]
U, C, B, H, V, D, W = range(7)
SITES = (2034, 2039, 2036, 1995, 1998, 1993, 2032)
OPENINGS = {54: (0, 0), 3: (0, 1), 14: (1, 0), 1: (1, 1)}
PORTS = (
    (1, 7, 8),
    (0, 2, 6),
    (1, 9, 3),
    (2, 10, 4),
    (3, 11, 5),
    (4, 12, 6),
    (1, 5, 13),
)
PERIOD = (
    ((0, 0, 0, 0, 0, 0, 0), {8, 11}),
    ((1, 0, 1, 0, 0, 0, 1), {12}),
    ((0, 0, 0, 1, 0, 1, 0), {9, 13, 7}),
    ((1, 0, 0, 0, 1, 0, 0), {10}),
)
PROGRAM = {"F": (0, 0), "T": (1, 0), "L": (0, 1), "J": (1, 1)}


def continuation(x, y):
    # Available jobs and first payee indices in PORTS.
    return ((1 + x, 0, y, 0, 3 - y, 0, 2 - x), (2, x, 2 * y, 2 * y, 0, 1, x))


def tickets(report, jobs):
    n, d = report
    assert len(jobs) == 7 and all(0 <= q <= min(3, k) for q, k in zip(jobs, n))
    return tuple(
        (i, PORTS[i][(d[i] + t) % 3]) for i in range(7) for t in range(jobs[i])
    )


def advance(report, jobs, incoming):
    edges = tickets(report, jobs)
    n, d = report
    after = tuple(
        n[i] - jobs[i] + incoming[i] + sum(v == i for _, v in edges) for i in range(7)
    )
    doors = tuple((d[i] + jobs[i]) % 3 for i in range(7))
    return (after, doors), edges


def action(report, command):
    """One S-to-S interval. Program receives no opening, bit or order label."""
    first, second = PROGRAM[command]
    history = []
    for j, (incoming, expected) in enumerate(PERIOD):
        jobs = [n if i % 2 == j % 2 else 0 for i, n in enumerate(report[0])]
        if j == 2:
            if first:
                jobs[B] = min(2, jobs[B])
            if second:
                jobs[W] = min(1, jobs[W])
        report, edges = advance(report, jobs, incoming)
        assert sorted(v for _, v in edges if v >= 7) == sorted(expected)
        history.append(edges)
    # The two post-intake permissions respond only to actual local receipts.
    for arm, trigger, itinerary in (
        (first, (C, B), (B, H, V)),
        (second, (D, W), (W, C, U)),
    ):
        if arm and trigger in history[3]:
            for i, v in zip(itinerary, itinerary[1:]):
                jobs = [int(k == i) for k in range(7)]
                report, edges = advance(report, jobs, (0,) * 7)
                assert edges == ((i, v),)
                history.append(edges)
    return report, history


def readout(report):
    # Free run. C at the next P and S intakes.
    _, hist = action(report, "F")
    return tuple(int((C, U) in hist[j]) for j in (1, 3))


def archived():
    """Use all four openings, U's signed book and seven separate S5 quotes."""
    _, _, rings, chart, _ = LAB["LAYOUT"](5)
    ring = rings[1]
    assert ring[:7] == SITES and chart[SITES[U]][1] == (2045, 2039, 1941)
    origin = tuple(
        next(chart[u][0].index(v) for v in SITES if v in chart[u][0]) for u in SITES
    )
    panel = LAB["load"]("aliases")
    for i, (x, y) in OPENINGS.items():
        amounts, doors, pages, _, offers = panel[i]
        LAB["witness"](chart, ring, pages, amounts, doors)
        ports, data = LAB["passive"](chart, ring, pages, 22)
        assert ports == PORTS and data == PERIOD * 5 + PERIOD[:2]
        n = tuple(0 if j % 2 else amounts[j // 2] for j in range(7))
        d = tuple((v - o) % 3 for v, o in zip(doors, origin, strict=True))
        report = n, d
        book = [q % 8 for q in bytes.fromhex(pages[str(SITES[U])])]
        groups = [set(g) for intake, g in groupby(book, key=lambda w: w >= 3) if intake]
        for j in range(20):
            report, out = INV["step"](ports, report, data[j][0])
            assert out == data[j][1]
            if j % 2:
                expected = {3 if j % 4 == 1 else 5}
                if report[0][U] == 2:
                    expected.add(4)
                assert groups[j // 2] == expected
            if j % 4 == 3:
                a, b = (x, y) if j % 8 == 3 else (1 - y, 1 - x)
                assert report == continuation(a, b)
        # These are single-buyer bids on separate copies.
        stock, hands = [], []
        for u, o in zip(SITES, origin, strict=True):
            offer = offers[str(u)]
            stock.append(12 - LAB["BILL"](u, chart, offer))
            hands.append((bytes.fromhex(offer[1][str(u)])[0] % 8 - o) % 3)
        assert (tuple(stock), tuple(hands)) == report
    return True


def check():
    assert archived()
    table = {}
    for x, y in product(range(2), repeat=2):
        origin = continuation(x, y)
        assert readout(origin) == (1 - x, 1 - y)
        # Unconditional attempt on the B then H route.
        plain = origin
        for i in (B, H):
            jobs = [int(k == i and plain[0][k] > 0) for k in range(7)]
            plain, _ = advance(plain, jobs, (0,) * 7)
        assert plain == continuation(x, 0)
        for name, (p, q) in PROGRAM.items():
            after, history = action(origin, name)
            assert ((C, B) in history[3]) == (x == 0)
            assert ((D, W) in history[3]) == (y == 1)
            a, b = y if q else 1 - y, x if p else 1 - x
            assert after == continuation(a, b)
            assert sum(map(len, history)) == 21 + 2 * (a - x - b + y)
            if name == "F":
                assert len(history) == 4
        for word in ("FF", "JJ", "TL", "LT", "TJ", "JT", "TJLJ", "TTTT"):
            after, count = origin, 0
            for letter in word:
                after, history = action(after, letter)
                count += sum(map(len, history))
            want = {"TJ": (x, 1 - y), "JT": (1 - x, y), "TJLJ": (1 - x, 1 - y)}
            a, b = want.get(word, (x, y))
            assert after == continuation(a, b)
            assert readout(after) == (1 - a, 1 - b)
            assert count == 21 * len(word) + 2 * (a - x - b + y)
            if word in ("TJ", "JT"):
                table[x, y, word] = readout(after), count
    return table


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for key, value in check().items():
        print(key, value)
