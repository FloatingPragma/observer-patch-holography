"""Finite two-bill certificate. Run with python3 -IBS recurrence.py.

The state observed just after each far sponsor turn and its reply retains the
six nonsponsor holdings and all eight next doors. Both sponsors can make all
three issues on each of their turns under the explicit grant bound below.
Their holdings and journal lengths then do not affect future issues.
"""

from collections import Counter
from itertools import product


IDS = (19, 8, 21, 38, 23, 10, 3, 40)
NEAR = (
    (42, 42, 8), (19, 21, 3), (42, 38, 8), (23, 21, 42),
    (40, 10, 38), (23, 42, 3), (8, 10, 42), (42, 42, 23),
)
SPONSORS = (19, 40)
# Pair, first sponsor, and initial hands in IDS order. Both priority orders apply.
MENU = (
    ((10, 3), 19, "00000121"),
    ((10, 3), 40, "00022121"),
    ((10, 3), 40, "01000121"),
    ((10, 3), 19, "01001121"),
    ((10, 3), 40, "02101121"),
    ((21, 38), 40, "00020101"),
    ((21, 38), 19, "00021101"),
    ((21, 38), 40, "01021101"),
    ((21, 38), 19, "01022201"),
    ((21, 38), 19, "02020121"),
)
# Columns for threshold m = r + 3n, r in (5, 6, 7). Add 4n and
# subtract the relay's first door from TURN to get the grant turn T.
TURN = {1: (10, 10, 11), 2: (10, 11, 12)}
SKIP = {1: (2, 2, 1), 2: (2, 4, 3)}
BIT = {1: ("1010", "1010", "1010"), 2: ("1100", "0110", "0110")}


def openings():
    return {
        (priority, pair, tuple(map(int, hands)), first)
        for priority, (pair, first, hands) in product((False, True), MENU)
    }


def half(state, actor, priority):
    stock, hand = map(list, state)
    due = [[] for _ in IDS]
    outputs = [[] for _ in IDS]
    for i, u in enumerate(IDS):
        if (u - actor) % 2:
            continue
        for _ in range(3 if u in SPONSORS else min(3, stock[i] - 1)):
            d = hand[i]
            outputs[i].append(d)
            hand[i] = (d + 1) % 3
            v = NEAR[i][d]
            if u not in SPONSORS:
                stock[i] -= 1
            if v != 42:
                due[IDS.index(v)].append(u)
    for i, u in enumerate(IDS):
        due[i].sort(reverse=priority)
        if u not in SPONSORS:
            stock[i] += len(due[i])
    return (tuple(stock), tuple(hand)), outputs, due


def mark(bits):
    assert len(bits) == 17
    return sum(bits[1:]), sum(a < b for a, b in zip(bits, bits[1:]))


def audit(key, prep):
    priority, pair, hands, first = key
    source = pair[1]
    sponsor, relay = (19, 8) if source == 3 else (40, 23)
    src, far, mid = map(IDS.index, (source, sponsor, relay))
    h = hands[mid]
    initial = tuple(
        0 if u in SPONSORS else int(u not in pair or u == pair[prep-1])
        for u in IDS
    )
    state = initial, hands
    # When the other sponsor starts, use its first service as the lead-in.
    # Nonsponsors hold at most one unit then. No source or far receipt occurs.
    if first != sponsor:
        state, _, due = half(state, first, priority)
        assert not due[src] and not due[far]

    def turn(before):
        inside, _, incoming = half(before, sponsor, priority)
        out, issues, payments = half(inside, 59 - sponsor, priority)
        assert incoming[mid].count(sponsor) == 1
        assert payments[far] in ([], [relay])
        assert int(0 in issues[mid]) == len(payments[far])
        local = (
            int(source in incoming[mid]), len(incoming[mid]) - 1 - int(source in incoming[mid]),
            tuple(issues[mid]),
        )
        return out, len(payments[src]), len(payments[far]), local

    # Stop at credit four, then take exactly four more turns with no pulse.
    # The last intake before this boundary also supplies the lower-end control.
    origin = 6 + prep - h
    states, sales = [state], []
    credit = 0
    for t in range(1, origin + 5):
        state, new, _, _ = turn(state)
        if new:
            credit += new
            # On a held copy the source gets up to three issues with no incoming
            # payments. It keeps one resident unit and the first refusal costs
            # one grant, as does each subsequent issue under that protocol.
            q = state[0][src] - 1
            assert 0 <= q <= 2
            sales.append((t, credit, q))
        states.append(state)
    assert states[origin] == states[origin + 4]
    assert [(n, q) for t, n, q in sales if t <= origin][-2:] == [(3, 1), (4, 1)]
    assert (origin, 4, 1) in sales
    cycle = [(t - origin, n, q) for t, n, q in sales if t > origin]
    expected = [(3, 6, 2), (4, 7, 1)] if prep == 1 else [(2, 5, 1), (3, 6, 1), (4, 7, 1)]
    assert cycle == expected
    # The repeated state and fixed next lane suffice by determinism. Each
    # repetition adds three source credits. Threshold shifts of three thus
    # reproduce both the pre-grant state and the two successive work readings.

    for r in (4, 5, 6, 7):
        j = next(i for i, (_, n, _) in enumerate(sales) if n >= r)
        current, n, q = sales[j]
        prior = sales[j-1][2]
        column = (r - 5) % 3
        assert current == TURN[prep][column] - h - 4 * (r == 4)
        assert n - r == int(prep == 1 and r == 5)
        assert q == 1 + int(prep == 1 and r in (5, 6))
        if r == 4:
            assert (prior, q) == (1, 1)
        else:
            assert max(q, prior) == 3 - prep

        stock, hand = states[current]
        funded = list(stock)
        funded[src] += 5
        future = [(tuple(funded), hand)]
        passive = states[current]
        bits, groups = [], []
        plain, unchanged = [], []
        for _ in range(9):
            after, _, bit, row = turn(future[-1])
            future.append(after)
            bits.append(bit)
            groups.append(row)
            passive, _, bit0, row0 = turn(passive)
            plain.append(bit0)
            unchanged.append(row0)
        assert future[5] == future[9]
        # Four further turns now reproduce the same projected state and
        # outputs. The earlier part of the response can be checked directly.
        d = SKIP[prep][column]
        word = tuple(map(int, BIT[prep][column]))
        assert tuple(bits[d:]) == (word * 2)[:9-d]
        assert bits[d-1] != word[-1]
        assert sum(word) == 2
        if r == 5 and h == 0:
            # At m=101, T=138 and the first steady bit is turn 141.
            # Its predecessor is still transient. This changes the rise count.
            assert 4 * 32 + current == 138
            assert mark((bits[d-1],) + word * 4) == (8, 4 * (3 - prep) - 1)
        # Four rotations cover every possible first measured turn. Include
        # the true previous bit to count rises using 17 actual positions.
        for offset in range(4):
            row = (word * 5)[offset:offset + 17]
            assert mark(row) == (8, 4 * (3 - prep))
            assert (mark(row)[1] == 4 * max(q, prior)) == (r != 4 or prep == 2)
        switch = 4*((r+1)//3) + 4 - h + int(prep == 2 and r%3 == 1)
        gap = switch - current
        assert gap in (1, 2)
        assert groups[:gap-1] == unchanged[:gap-1]
        assert groups[gap-1] != unchanged[gap-1]
        assert bits[:gap] == plain[:gap] and (bits[gap], plain[gap]) == (1, 0)


def sample(prep, h, m, start):
    """Return (grant turn, first steady bit, sufficient sponsor grant).

    start is the first of sixteen measured turns. Complete the next turn too.
    The grant bound takes no credit for any receipts and need not be optimal.
    """
    assert m >= 5 and h in (0, 1, 2) and prep in (1, 2)
    n, column = divmod(m - 5, 3)
    current = 4*n + TURN[prep][column] - h
    steady = current + SKIP[prep][column] + 1
    assert start >= steady + 1
    return current, steady, 3 * (start + 16)


def check():
    keys = openings()
    assert len(keys) == 20
    assert Counter(key[0] for key in keys) == {False: 10, True: 10}
    for key, prep in product(keys, (1, 2)):
        audit(key, prep)
    for m, h, prep in product(range(5, 101), range(3), (1, 2)):
        assert sample(prep, h, m, 141)[2] == 471
    print("40 initial cases, 120 periodic grant representatives, 40 boundary controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
