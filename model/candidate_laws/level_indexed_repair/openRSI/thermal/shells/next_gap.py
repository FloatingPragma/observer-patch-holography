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


def prefix(word, index):
    # Which reports have already arrived before this tick?
    return tuple(word[: min(index, 16)])


def make(panel, t, margin=0):
    # Only first three purchases used to compile the two tables.
    q = Q(29, 15)
    alpha, beta = 1 + t / q, 1 + t * P
    gamma, delta = 1 / P + t, q + t
    periods = [198 + t * r for r in RATES]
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
            size = (198, RATES[trial])[side]
            assert len(w) == 3 * size
            low, high = (alpha, beta) if not side else (gamma, delta)
            z = []
            for i in range(len(w)):
                lap, j = divmod(i, size)
                node = (side, prefix(w, i), min(1, lap), j)
                z.append((node, max(0, lap - 1) * periods[trial]))
                if i:
                    edge(z[i - 1], z[i], low - margin)
                    edge(z[i], z[i - 1], -high - margin)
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


def compile_clocks(data, t, margin):
    sample = [
        [word[: 3 * (198, r)[i]] for i, word in enumerate(pair)]
        for pair, r in zip(data, RATES, strict=True)
    ]
    v, scale = make(sample, t, margin)
    assert len(v) == 2023
    labels = [
        {prefix(w[side], 16): r for w, r in zip(sample, RATES, strict=True)}
        for side in [0, 1]
    ]
    assert all(len(m) == 3 for m in labels)
    return v, scale, t, labels


def local(program, side, word):
    values, scale, t, labels = program
    history = []
    period = None
    for i, mark in enumerate(word):
        if i == 16:
            r = labels[side][tuple(history)]
            size = (198, r)[side]
            period = int((198 + t * r) * scale)
        lap, j = (0, i) if i < 16 else divmod(i, size)
        node = (side, tuple(history), min(lap, 1), j)
        new = values[node]
        if lap > 1:
            new += (lap - 1) * period
        yield new
        # Only after the date is set may this report be used.
        if i < 16:
            history.append(mark)


def test(program, data, margin):
    _, scale, t, _ = program
    q = Q(29, 15)
    bounds = [(1 + t / q, 1 + t * P), (1 / P + t, q + t)]
    for rows in data:
        dates = [list(local(program, i, w)) for i, w in enumerate(rows)]
        for side, w in enumerate(rows):
            y = dates[side]
            steps = [b - a for a, b in zip(y, y[1:])]
            low, high = bounds[side]
            assert (
                min(steps) > 0
                and min(steps) >= (low - margin) * scale
                and max(steps) <= (high + margin) * scale
            )
            if margin:
                assert Q(max(steps), min(steps)) < Q(13668, 10000)
            assert (
                min(y[i] - dates[1 - side][m - 1] for i, m in enumerate(w) if m > 0)
                >= margin * scale
            )


def check():
    a, b = records()
    assert a == b  # endpoint histories only
    assert Q(7, 5) ** 2 < Q(29, 15) / P < Q(3, 2) ** 2
    for t, eps in [(Q(7, 5), 0), (Q(3, 2), 0), (Q(3537, 2500), Q(1, 10000))]:
        program = compile_clocks(a, t, eps)
        test(program, a, eps)
        print(
            "template positions",
            len(program[0]),
            "parameter",
            t,
            "strict margin",
            eps,
            flush=True,
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
