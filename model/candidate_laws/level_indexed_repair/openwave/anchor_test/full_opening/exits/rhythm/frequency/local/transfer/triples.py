"""Apply the unchanged lookup to three grants and score the independent forecasts."""

from bisect import bisect_right
from collections import Counter
from itertools import combinations_with_replacement, pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "read.py"))
P = run_path(str(M["EXITS"] / "lattice/spatial_reading/read.py"))["ROUTES"]
D, S, L, R, V = M["D"], M["S"], M["L"], M["R"], M["V"]


def eligible(hand, lane):
    # Necessary condition for 24 windows. Keep only whole-intake counts and
    # the latest delivered credit. Every priority gives this same projection.
    h = hand.copy()
    counts = [0] * 39
    cash = [0, 300] + [0] * 37
    mark = [0] * 39
    seen = []
    for _ in range(600):
        old = counts[32]
        load = counts[0]
        for u in range(lane, 38, 2):
            n = min(cash[u], 3)
            cash[u] -= n
            for _ in range(n):
                v = D[u][h[u]]
                h[u] = (h[u] + 1) % 3
                cash[v] += 1
                counts[v] += 1
                if mark[u] > mark[v]:
                    mark[v] = mark[u]
        mark[11] = counts[11]
        lane ^= 1
        if load < 2 <= counts[0]:
            cash[0] += 300
        if old < 54 <= counts[32]:
            cash[32] += 2
        if counts[32] > old and counts[32] >= 126:
            if counts[32] != old + 1:
                return False
            seen.append(mark[32])
            if len(seen) == 6:
                if tuple(b - a for a, b in pairwise(seen)) not in S["FIVE"]:
                    return False
                seen.pop(0)
            if counts[32] == 154:
                return True
    raise AssertionError("unreached window")


def accepted(size):
    _, slots, h0, base, _, _ = next(row for row in M["cases"]() if row[0] == 1744)
    examined = 0
    for p in combinations_with_replacement(V, size):
        examined += 1
        h = h0.copy()
        for u in p:
            while u != 38:
                lane = 1 - u % 2
                v = D[u][h[u]]
                h[u] = (h[u] + 1) % 3
                u = v
        if eligible(h, lane):
            yield p, h, lane, slots

    assert examined == 9880 and size == 3


def routes(data, slots):
    pages, intakes, reports, _ = data
    book = L["Books"](slots, pages)
    pulses = [
        t
        for (_, x), (_, y), (t, z) in zip(reports, reports[1:], reports[2:])
        if z - y == 5 or (y - x, z - y) == (4, 3)
    ]
    c = 0
    for pos, n, _ in intakes:
        c += n
        if 131 <= c <= 154 and pos in book.got[32][21] and pos + 1 in book.sent[32][21]:
            links = [book.via(pos + 1, path) for path in P]
            r, u, v = [book.got[18][17].index(i) for i in links]
            t = bisect_right(book.ticks[18], links[0])
            passage = book.via(pos + 1, P[1][:7])
            z = book.ticks[34][bisect_right(book.ticks[34], passage)]
            d = D[34][book.rows[34][z - 1] - 248]
            assert reports[-1][0] >= t + 24
            dates = tuple(q - t for q in pulses if t < q <= t + 24)
            yield (u - r, v - r, d, dates)


def judge(data, slots, bits, amount):
    a, b = bits
    marks = list(routes(data, slots))

    def predict(delta):
        return tuple(sorted([2, 14] * b + [8 + delta, 20 + delta] * a))

    old = all(z == predict(0) for _, _, _, z in marks)
    corrected = all(z == predict(int(d != 29)) for u, v, d, z in marks)
    cost = all(b + a * (u == 2) == amount for u, v, _, _ in marks)
    restricted = all((u, v) == (2 * a, 2 * b) for u, v, _, _ in marks)
    return marks, (old, corrected, a + b == amount, cost, restricted)


def panel():
    for p, h, lane, slots in accepted(3):
        data = M["window"](h, slots, lane)
        hits = M["read"](data, slots)
        answer = M["outcome"](hits)
        if not answer or not answer[1]:
            yield p, None
            continue
        bits = answer[0]
        amount = R["price"](h)
        checked = judge(data, slots, bits, amount)
        # Only the slot order in each whole intake changes. Test the
        # confirmed rows in the other orientation explicitly as well.
        rev = [s[::-1] for s in slots]
        control = M["window"](h, rev, lane)
        assert hits == M["read"](control, rev)
        assert judge(control, rev, bits, amount) == checked
        yield p, (bits, amount, *checked)


def check():
    filtered = list(panel())
    assert len(filtered) == 129
    confirmed = [row for _, row in filtered if row]
    assert len(confirmed) == 34
    for _, _, m, _ in confirmed:
        assert len(m) == 4 and len(set(m)) == 1
    assert Counter(row[0] for row in confirmed) == {(0, 0): 28, (1, 0): 5, (0, 1): 1}

    def score(selected):
        return [
            len(selected),
            sum(bool(row[2][0][-1]) for row in selected),
            *(sum(q) for q in zip(*(row[-1] for row in selected))),
        ]

    assert score(confirmed) == [34, 25, 15, 11, 3, 3, 9]
    active = [row for row in confirmed if any(row[0])]
    assert score(active) == [6, 6, 6, 2, 0, 0, 3]
    assert all(row[1] is None for row in active)
    narrow = [row for row in confirmed if row[-1][-1]]
    assert score(narrow) == [9, 9, 3, 1, 0, 0, 9]
    print(
        "9,880 triples. Forecasts pass in these counts",
        score(confirmed),
        score(active),
        score(narrow),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
