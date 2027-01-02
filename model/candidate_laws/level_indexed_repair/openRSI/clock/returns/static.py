"""Late paired returns in seed 1486 and exact controls for fixed delivery delays."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

MENU = run_path(str(Path(__file__).resolve().with_name("menu.py")))
BASE = MENU["BASE"]
T, C, U = (BASE[key] for key in ("T", "C", "U"))
positions = BASE["occurrences"]


def inspect(row, extra):
    turn, k = 82 + 4 * row[1], 42 + 2 * row[1]
    books = BASE["decode"](row)
    if extra:
        _, arms = MENU["compare"](row, books, turn)
    else:
        arms = tuple(BASE["groups"](books[u], row[6], u) for u in (8, 21))
        BASE["loops"](arms, turn)
    (rx8, tx8), (rx21, tx21) = arms
    # Link every 8 -> 21 and 21 -> 8 payment by its directed ordinal.
    source = dict(zip(positions(rx21, 8), positions(tx8, 21), strict=True))
    back = dict(zip(positions(rx8, 21), positions(tx21, 8), strict=True))
    j = 196 if extra else 194
    assert turn <= 150 and j - 3 >= turn + 2
    for i in (j, j + 4):
        last = back[i]
        assert last == back[i - 4] + 2
        assert (source[last - 1], source[last]) == (i - 3, i - 1)
    path = BASE["onward"](books, k, turn, (19, 8, 3, 10, 23))
    for u, leaf in ((19, 8), (40, 23)):
        assert tuple(z for z in books[u] if z < 0) == (-42, -42, -leaf) * 200
    return arms, path


def records():
    panels = (
        (T["records"](), False),
        (C["records"](), False),
        (U["records"](T), False),
        (MENU["PANEL"]["records"](), True),
    )
    totals = Counter()
    for rows, extra in panels:
        table = {tuple(row[:6]): row for row in rows}
        assert len(table) == len(rows)
        for key, row in table.items():
            if key[0]:
                continue
            rev = table[(True, *key[1:])]
            arms, (i, m) = inspect(row, extra)
            other, (j, n) = inspect(rev, extra)
            for (x, y), (a, b) in zip(arms, other, strict=True):
                assert y == b and [g[::-1] for g in x] == a
            assert i == j and n == m + 1
            totals[extra, n - (82 + 4 * row[1])] += 1
    assert totals == {(False, 3): 96, (False, 4): 256, (True, 4): 144}
    print("Late returns on", sum(totals.values()), "priority pairs", dict(totals))


def controls():
    """Tail coordinate with exp(b)=2. Choose its scale so a flight adds delta."""
    count = 0
    for out, direct, lag1, lag2, h8, h21, pilot_h, pilot_w in product(
        range(3),
        range(3),
        range(2),
        range(2),
        (1, 2),
        (1, 2),
        (False, True),
        (False, True),
    ):
        period = 2 + lag1 + lag2 + h8 + h21
        recovery = 3 * period // 2
        z, zz = Q(2**40), Q(2 ** (40 + 4 * period))

        def wait(x, duration, pilot):
            return x + duration if pilot else x * 2**duration

        def worker(target, ratio, earlier):
            offset = 3 if earlier else 1
            x = target * ratio / 2 ** (offset * period - h8)
            x = wait((x + out) * 2**lag1, h21, pilot_h)
            if earlier:
                x = wait(x, recovery, pilot_w)
            return (x + 2 - out) * 2**lag2

        for earlier in (False, True):
            for start, end in ((1, 1), (1, Q(3, 4)), (Q(3, 4), Q(3, 4))):
                change = worker(zz, end, earlier) - worker(z, start, earlier)
                bound = Q(1, 4) / (2 ** (2 * period - recovery) if earlier else 1)
                assert change <= bound * (zz - z)
                if start == end == 1 and not pilot_h and not pilot_w:
                    assert change == bound * (zz - z)
        # Constant proper lag one at the sponsor receiver.
        first, last = [v / 2**direct + 2 * direct for v in (z, zz)]
        assert last - first == (zz - z) / 2**direct
        assert last > first * 2 ** (2 * recovery)
        # A variable hold can instead hit both nominal targets by construction.
        if direct:
            assert 1 < z / first < zz / last
        count += 1
    print(count, "exact controls for propagation and waiting")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    records()
    controls()
