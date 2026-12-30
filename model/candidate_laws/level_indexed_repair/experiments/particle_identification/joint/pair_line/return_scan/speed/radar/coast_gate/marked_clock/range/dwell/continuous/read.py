"""Read the two uninterrupted local clocks and give exact sharp timing witnesses."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "read.py"))
W, V, S, H, J, X = (M[k] for k in ("W", "V", "S", "H", "J", "X"))
COAST = M["PATH"]
R = COAST[1]
B, K = M["R"]["B"], M["R"]["K"]
U, ROOT = M["UNIT"], M["ROOT"]


def clocks(books):
    return [
        [n for p, q, _, n in books[home] if (p, q) == (motor, home)]
        for home, motor in ((W, S), (V, R), (W, H))
    ]


def rate_bounds(base, turns):
    prior = defaultdict(list)
    for a, b in base:
        prior[b].append(a)

    @cache
    def ancestors(b):
        return frozenset(a for p in prior[b] for a in (p, *ancestors(p)))

    w, v, _ = turns
    # i < phi+j*P < m whenever the bilateral records order these landmarks.
    lower, upper = [], []
    for j, x in enumerate(v, 1):
        lo = [i for i, y in enumerate(w, 1) if y in ancestors(x)]
        hi = [i for i, y in enumerate(w, 1) if x in ancestors(y)]
        if lo:
            lower.append((max(lo), j))
        if hi:
            upper.append((min(hi), j))
    lows = [(F(0), None)]
    highs = []
    for i, j in lower:
        for m, k in upper:
            if j > k:
                lows.append((F(i - m, j - k), (i, j, m, k)))
            elif k > j:
                highs.append((F(m - i, k - j), (i, j, m, k)))
            else:
                assert i < m
    return max(lows, key=lambda x: x[0]), min(highs, key=lambda x: x[0])


def witness(base, turns, commands, goals, strict):
    edges = {(a, b, int(strict)) for a, b in base}

    def equal(a, b, v):
        assert (v * U).denominator == 1
        edges.update(((a, b, int(v * U)), (b, a, -int(v * U))))

    offsets = (0, F(1, 2), -F(1, 8)) if strict else (0, 1, 0)
    for ticks, delta in zip(turns, offsets, strict=True):
        for i, node in enumerate(ticks, 1):
            equal(ROOT, node, i + delta)
    for (a, b), target in zip(commands, goals, strict=True):
        equal(a, b, target)
    dates = M["dates"](edges)
    assert [dates[y] - dates[x] for x, y in commands] == list(goals)
    return dates


def read(key, row):
    books, loc, t, _, _ = M["extract"](row)
    base = loc | {pair for pairs in t.values() for pair in pairs}
    turns = clocks(books)
    for motor, ticks in zip((S, R, H), turns, strict=True):
        outgoing = [q for p, q, tag, _ in books[motor] if p == motor]
        assert len(ticks) == row["ticks"][str(motor)] and len(outgoing) == 3 * len(
            ticks
        )
        assert len(set(outgoing[:3])) == 3 and outgoing == outgoing[:3] * len(ticks)
        assert all(
            row["retirement"][f"{motor}/{q}"] == len(ticks) for q in outgoing[:3]
        )
    assert row["charts"][str(W)][1] == [V, H, S]
    command = []
    for site, start, n, why in row["grants"]:
        if why != "command":
            continue
        assert site == W and n == 3
        cmds = [node for p, q, _, node in books[W][start:] if (p, q) == (W, V)]
        a = cmds[0]
        (b,) = [
            z
            for (p, q, _), pairs in t.items()
            if (p, q) == (W, V)
            for x, z in pairs
            if x == a
        ]
        command.append((a, b))

    def index(ticks, x):
        assert all(y[0] == x[0] for y in ticks)
        return sum(len(y[1]) < len(x[1]) for y in ticks)

    code = key.split("/")[1]
    assert len(command) == 2 - ("-" in code)
    bins = [(index(turns[0], a), index(turns[1], b)) for a, b in command]
    expected = {
        "DM": [(6, 5), (19, 18)],
        "MD": [(7, 6), (19, 18)],
        "DD": [(6, 5), (18, 17)],
        "MM": [(7, 6), (20, 19)],
        "D-": [(6, 5)],
    }
    assert bins == expected[code]
    for i, kind in enumerate(code):
        # Fresh source paint distinguishes this pilot from every earlier pilot
        # and every paid winding operation in this continuing book.
        mark = 1 << (2 * i)

        def payments(a, b):
            return [
                (tag, pairs)
                for (p, q, tag), pairs in t.items()
                if (p, q) == (a, b) and tag & mark
            ]

        assert all(payments(a, b) for a, b in ((J, B), (B, K), (K, V)))
        departure = next(
            k
            for k, (p, q, tag, _) in enumerate(books[J])
            if (p, q) == (J, B) and tag & mark
        )
        returning = [(p, q, tag) for p, q, tag, _ in books[J][:departure] if tag & mark]
        if kind == "M":
            outbound = next(
                k
                for k, (p, q, tag) in enumerate(returning)
                if (p, q) == (J, X) and not tag & (2 * mark)
            )
            assert any(
                (p, q) == (X, J) and tag & (2 * mark)
                for p, q, tag in returning[outbound + 1 :]
            )
        else:
            assert all((p, q) != (X, J) for p, q, tag in returning)
        for a, b in zip(COAST, COAST[1:]):
            hits = payments(a, b)
            if kind == "-":
                assert not hits
            else:
                earliest = min(
                    ((tag, x, y) for tag, pairs in hits for x, y in pairs),
                    key=lambda item: len(item[1][1]),
                )
                assert bool(earliest[0] & (2 * mark)) == (kind == "M")
        if kind == "-":
            continue
        a, b = command[i]
        # The marked V acknowledgment after the release returns to W before
        # W's next S tick. Both legs and the receiver service are positive.
        ack = min(
            (x for p, q, tag, x in books[W] if (p, q) == (V, W) and tag & mark),
            key=lambda x: len(x[1]),
        )
        assert index(turns[0], a) == index(turns[0], ack)
        assert len(a[1]) < len(ack[1])
        vack = min(
            (x for p, q, tag, x in books[V] if (p, q) == (V, W) and tag & mark),
            key=lambda x: len(x[1]),
        )
        assert len(b[1]) < len(vack[1])
    if code == "D-":
        return
    lo, hi = rate_bounds(base, turns)
    rates = {
        "DM": (F(12, 13), F(19, 18)),
        "MD": (F(11, 12), F(19, 18)),
        "DD": (F(11, 12), F(18, 17)),
        "MM": (F(12, 13), F(20, 19)),
    }
    assert (lo[0], hi[0]) == rates[code]
    for ds in [(0, 1), (1, 0)]:
        witness(base, turns, command, ds, False)
    witness(base, turns, command, [F(1, 4)] * 2, True)
    print(key, bins, "period bounds", lo, hi, "sharp change (-1,1)")


if __name__ == "__main__":
    assert __debug__
    data = M["load"](HERE / "books.json.gz")
    assert len(data) == 10
    for k, row in data.items():
        read(k, row)
