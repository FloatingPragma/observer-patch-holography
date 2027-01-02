"""Can 19 and 40 set the next gap from the local past without being told the trial?"""

from collections import deque
from fractions import Fraction as Q
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "tick_spread.py"))
T = S["T"]
P = Q(85, 88)
RATES = (150, 147, 144)
SEVEN = (150, 147, 147, 144, 144, 144, 144)


def bounds(t, revised, current):
    if revised:
        d = current
        return [(Q(1), t * P), (t, (65 + d + (6 + d) * (1 - P) * t) / (33 + d))]
    q = Q(29, 15)
    return [(1 + t / q, 1 + t * P), (1 / P + t, q + t)]


def period(t, r, revised):
    return Q(90 + r) if revised else 198 + t * r


def prefix(word, index):
    # Include only the reports allowed at this decision.
    return tuple(word[: min(index, 16)])


def make(panel, t, margin, rates, current):
    # Only first three purchases used to compile the two tables.
    revised = rates == SEVEN
    (alpha, beta), (gamma, delta) = bounds(t, revised, current)
    periods = [period(t, r, revised) for r in rates]
    scale = lcm(
        *(v.denominator for v in (alpha, beta, gamma, delta, Q(margin), *periods))
    )
    adj = {}

    def edge(a, b, weight):
        u, i = a
        v, j = b
        distance = (weight + i - j) * scale
        assert distance.denominator == 1
        adj.setdefault(u, []).append((v, int(distance)))
        adj.setdefault(v, [])

    for trial, rows in enumerate(panel):
        nodes = []
        for side, w in enumerate(rows):
            size = (198, rates[trial])[side]
            assert len(w) == 3 * size
            low, high = (alpha, beta) if not side else (gamma, delta)
            z = []
            for i in range(len(w)):
                lap, j = divmod(i, size)
                node = (side, prefix(w, i + current), min(1, lap), j)
                z.append((node, max(0, lap - 1) * periods[trial]))
                if i:
                    edge(z[i - 1], z[i], low - margin)
                    edge(z[i], z[i - 1], -high - margin)
            if revised:
                # Repeat both boundary phases from the first purchase.
                for k in (0, size - 1):
                    edge(z[k], z[k + size], periods[trial])
                    edge(z[k + size], z[k], -periods[trial])
            nodes.append(z)
        for side, w in enumerate(rows):
            for i, m in enumerate(w):
                if m > 0:
                    edge(nodes[1 - side][m - 1], nodes[side][i], margin)
    todo = deque(adj)
    queued = set(adj)
    value = dict.fromkeys(adj, 0)
    hops = dict.fromkeys(adj, 0)
    while todo:
        u = todo.popleft()
        queued.remove(u)
        for v, dist in adj[u]:
            if value[v] < value[u] + dist:
                value[v] = value[u] + dist
                hops[v] = 1 + hops[u]
                if hops[v] >= len(adj):
                    raise ValueError("positive cycle")
                if v not in queued:
                    queued.add(v)
                    todo.append(v)
    assert all(value[v] >= value[u] + d for u, row in adj.items() for v, d in row)
    return value, scale


def records():
    read = T["W"]["R"]["read"]
    extra = read(HERE / "rate_transfer.json.gz", T["M"]["EXTRA"])
    more = read(HERE / "three_replies.json.gz", T["DIGEST"])
    for rev, (key, c, d), (other, e, *_) in zip(
        (False, True), extra, more, strict=True
    ):
        assert key == other == [rev, 0, 0, 0, 113, 118]
        yield [
            tuple([v - (122 - i) for _, m in row[2:] for v in m[i]] for i in (0, 1))
            for row in (c, e, d)
        ]


def compile_clocks(data, t, margin, rates=RATES, current=False):
    sample = [
        [word[: 3 * (198, r)[i]] for i, word in enumerate(pair)]
        for pair, r in zip(data, rates, strict=True)
    ]
    v, scale = make(sample, t, margin, rates, current)
    assert len(v) == {RATES: 2023, SEVEN: 2691 if current else 2685}[rates]
    labels = [
        {prefix(w[side], 16): r for w, r in zip(sample, rates, strict=True)}
        for side in [0, 1]
    ]
    assert all(
        labels[side][prefix(row[side], 16)] == r
        for row, r in zip(sample, rates, strict=True)
        for side in (0, 1)
    )
    return v, scale, t, labels, rates == SEVEN, current


def local(program, side, word):
    values, scale, t, labels, revised, current = program
    history = []
    for i in range(len(word)):
        if current and i < 16:
            history.append(word[i])
        if i == 16:
            r = labels[side][tuple(history)]
            size = (198, r)[side]
            step = int(period(t, r, revised) * scale)
        lap, j = (0, i) if i < 16 else divmod(i, size)
        node = (side, tuple(history), min(lap, 1), j)
        new = values[node]
        if lap > 1:
            new += (lap - 1) * step
        yield new
        # With a preselected gap, read the new mark only after assigning the date.
        if not current and i < 16:
            history.append(word[i])


def verify(program, rows, margin, table_rows=None):
    _, scale, t, labels, revised, current = program
    if table_rows is None:
        table_rows = rows
    dates = [list(local(program, i, w)) for i, w in enumerate(table_rows)]
    for side, w in enumerate(rows):
        r = labels[side][prefix(table_rows[side], 16)]
        size = (198, r)[side]
        assert tuple(map(len, rows)) == (104 * 198, 104 * r)
        y = dates[side]
        assert len(y) == len(w)
        if revised:
            for i in (0, size - 1):
                assert all(
                    y[j + size] - y[j] == (90 + r) * scale
                    for j in range(i, len(y) - size, size)
                )
        steps = [b - a for a, b in zip(y, y[1:])]
        low, high = bounds(t, revised, current)[side]
        assert (
            0
            < (low - margin) * scale
            <= min(steps)
            <= max(steps)
            <= (high + margin) * scale
        )
        if margin:
            cap = (
                Q(137283 if current else 138244, 100000) if revised else Q(13668, 10000)
            )
            assert (high + margin) / (low - margin) < cap
        assert (
            min(y[i] - dates[1 - side][m - 1] for i, m in enumerate(w) if m > 0)
            >= margin * scale
        )
    return dates


def seven():
    source = run_path(str(HERE / "seven.py"))
    panels = source["S"]["T"]["READ"](HERE / "seven.json.gz", source["DIGEST"])
    for rev, (key, *trials) in zip((False, True), panels, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118]
        data = []
        for ((grants, start, *laps), _), r in zip(trials, SEVEN, strict=True):
            assert start == [121, 122] and len(laps) == 104
            assert source["allocations"]()[tuple(grants)] == r
            assert all(tuple(map(len, m)) == (198, r) for _, m in laps)
            data.append(
                tuple([v - start[1 - i] for _, m in laps for v in m[i]] for i in (0, 1))
            )
        for site, n in ((19, 12), (40, 10)):
            u, v = [source["event"](trials[j][0][2][0], site) for j in (0, 5)]
            assert u[: 2 * n] == v[: 2 * n] and sum(x >= 3 for x in u[: 2 * n]) == n
        yield data


def transfer(program, data, reference, eps):
    expected = [
        (150, 150),
        (147, 147),
        (147, 147),
        (144, None),
        (144, None),
        (None, None),
        (144, 144),
    ]
    calendars = []
    for j, (pair, answers) in enumerate(zip(data, expected, strict=True)):
        labels = tuple(program[3][i].get(prefix(w, 16)) for i, w in enumerate(pair))
        assert labels == answers
        original = reference[RATES.index(SEVEN[j])]
        changes = tuple(
            next(
                (k for k, (x, y) in enumerate(zip(w, o, strict=True), 1) if x != y),
                None,
            )
            for w, o in zip(pair, original, strict=True)
        )
        assert changes == (
            (9, 7) if j == 5 else (None, 7) if j in (3, 4) else (None, None)
        )
        # The forced-table control supplies the branch on a missed prefix.
        dates = verify(program, pair, eps, original if None in labels else None)
        calendars.append(dates)
    for i in (0, 1):
        assert len({tuple(c[i][:9]) for c in calendars}) == 1
        assert calendars[0][i][9] != calendars[5][i][9]


def lower(data, current, left, right):
    (a, b), (c, d) = data[0], data[5]
    assert a[:11] == c[:11] and b[:9] == d[:9]
    assert a[11] != c[11] and b[9] != d[9]
    assert b[50] == 80 and a[167] == 136
    assert a[17] == 16 and d[42] == 77

    def f(k):
        return (33 + current) * k * k - (6 + current) * (1 - P) * k - (65 + current) * P

    n = 137282 if current else 138243
    assert f(Q(n, 100000)) < 0 < f(Q(n + 1, 100000))
    assert f(P * left) < 0 < f(P * right)


def check():
    a, b = records()
    data, reverse = seven()
    # Check endpoint words in both priorities before sharing a replay.
    assert a == b and data == reverse and [data[i] for i in (0, 1, 6)] == a
    assert Q(7, 5) ** 2 < Q(29, 15) / P < Q(3, 2) ** 2
    for t, eps in [(Q(7, 5), 0), (Q(3, 2), 0), (Q(3537, 2500), Q(1, 10000))]:
        program = compile_clocks(a, t, eps)
        transfer(program, data, a, eps)
    print(
        "Frozen tables: 4 of 7 covered, misses 4,5,6. Forced control passes all seven.",
        flush=True,
    )
    for current, lo, mid in [(False, 1431, 1431223), (True, 1421, 1421273)]:
        left, right = Q(lo, 1000), Q(lo + 1, 1000)
        lower(data, current, left, right)
        for t, eps in [(left, 0), (right, 0), (Q(mid, 1000000), Q(1, 1000000))]:
            program = compile_clocks(data, t, eps, SEVEN, current)
            for pair in data:
                verify(program, pair, eps)
        print(
            "All seven, both priorities, 104 purchases. Current mark included",
            current,
            "strict spread below",
            1.37283 if current else 1.38244,
            flush=True,
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
