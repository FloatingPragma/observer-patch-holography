"""Compare the same finite history clock at U and P in the 26 working blanks."""

from collections import Counter
from pathlib import Path
from runpy import run_path

EM = run_path(str(Path(__file__).with_name("echo.py")))
B, E = EM["B"], EM["E"]


def extend(chart, books, fixed):
    """Date all retained pages respecting local order and ordinal transfers."""
    # Integer page ids with a common dummy predecessor numbered zero.
    size, start, sends = 0, {}, {}
    for a, word in books.items():
        start[a] = size + 1
        for j, d in enumerate(word, size + 1):
            if d < 3:
                sends.setdefault((a, chart[a][0][d]), []).append(j)
        size += len(word)
    sent = {e: iter(js) for e, js in sends.items()}
    prev, nxt, source, dest = [[0] * (size + 1) for _ in range(4)]
    for b, word in books.items():
        for j, d in enumerate(word, start[b]):
            if j > start[b]:
                prev[j], nxt[j - 1] = j - 1, j
            if d >= 3 and (a := chart[b][1][d - 3]) in books:
                i = next(sent[a, b])
                source[j], dest[i] = i, j
    pins = {start[a] + i: t for a, ds in fixed.items() for i, t in ds.items()}
    # A free page advances by 1/(size+1) of a slot. Pinned dates are integer slots.
    den = size + 1
    times = [-100 * den] + [None] * size
    queue = [j for j in start.values() if not source[j]]
    for j in queue:
        earliest = 1 + max(times[prev[j]], times[source[j]])
        times[j] = den * pins[j] if j in pins else earliest
        assert times[j] >= earliest
        if nxt[j] and times[source[nxt[j]]] is not None:
            queue.append(nxt[j])
        if dest[j] and times[prev[dest[j]]] is not None:
            queue.append(dest[j])
    assert len(queue) == size and None not in times
    return size


def clock(book, first, end, factor, origin, n):
    """Date one observer in fifths of U's units, twice from different histories."""
    groups = B["groups"](book)
    prefix = []
    raw = grouped = origin
    pins = {first: origin}
    prices = (12, 6, 6, 11, 12, 1)
    for g in groups:
        prefix.append(tuple(book[i] for i in g))
        if not first < g[-1] <= end:
            continue
        assert len(g) <= 2 and g[0] > first
        for i in g:
            key = book[max(0, i - 6 * (n - 1) + 1) : i + 1]
            boost = len(key) < 6 * (n - 1) and key[0] == 3 and key[-1] == 4
            assert boost == (book[0] >= 3 and book[i] == 4)
            raw += factor * (prices[book[i]] + 12 * boost)
            pins[i] = raw
        short = prefix[-4 * (n - 1) :]
        special = len(short) < 4 * (n - 1) and short[0] == (3, 5) and short[-1] == (4,)
        grouped += factor * (24 if special else 12)
        assert grouped == raw
    return pins


def history(keys, u, p, by_group, n):
    # Match P's final four complete groups against U's preceding record.
    stride = 4 if by_group else 6
    w = stride * (n - 1) - 1
    x, y = keys[p], keys[u]
    ends = range(w - 1, w - 1 + stride)
    for i in ends:
        assert x[i - w + 1 : i + 1] == y[i - w + 2 : i + 2]


def check():
    _, _, matched = B["check"]()
    supplied, held = E["load"](), E["load"](True)
    count = Counter()
    pages = 0
    for k, word in matched.items():
        lev, rev, pr, case, edit, paid = k
        if paid:
            continue
        assert word == "2010" * 4
        q = (supplied if edit == "base" else held)[k]
        chart, names, _ = E["panel"](lev, pr)
        u, p = names[65180], names[65157]
        groups = {a: B["groups"](q[a]) for a in (u, p)}
        cuts = [g[-1] for g in groups[u][17:55]]
        start = cuts[0]
        send = [g[-1] for g in groups[p][17:54:4]]
        assert send == [6 * j - 3 for j in range(5, 15)]
        assert chart[p][0][2] == u and chart[u][1][2] == p
        assert chart[p][1][0] == u and chart[u][0][0] == p
        assert q[p] == bytes([3, 5, 1, 2, 4, 0]) * 14
        assert q[u][start : cuts[-1] + 1] == bytes([5, 1, 2, 4, 0, 3]) * 9 + bytes(
            [5, 1, 2]
        )
        assert q[u][0] < 3 and len(groups[u][0]) < 3
        assert all(
            len(a) == len(b) < 3
            for a, b in zip(groups[u][1:55:2], groups[u][2:55:2], strict=True)
        )
        jobs = "".join(str(0 if q[u][g[-1]] < 3 else len(g)) for g in groups[u][17:55])
        assert jobs == "2010" * 9 + "20" and jobs[:16] == word
        keys = {a: [tuple(q[a][i] for i in g) for g in gs] for a, gs in groups.items()}
        if start != 26:
            assert q[u] == bytes([0, 1, 5, 2, 4, 0]) + q[p][:77]
        count[start + 1] += 1
        for j, d in enumerate(send[:-1]):
            assert (
                q[u][: cuts[4 * j + 3] + 1].count(0) == q[p][: d + 4].count(3) == j + 6
            )
            assert q[u][: cuts[4 * j] + 1].count(5) == q[p][: d + 1].count(2) == j + 5
        for n in range(8, 15):
            if start == 26:
                assert q[u] == bytes([0]) + q[p][:83]
                history(q, u, p, False, n)
                history(keys, u, p, True, n)
            h = n - 5
            up = clock(q[u], start, cuts[4 * h + 1], 5, 0, n)
            pp = clock(q[p], send[0], send[h], 4, -4, n)
            assert [up[i] for i in cuts[: 4 * h + 2]] == [
                60 * j for j in range(4 * h + 2)
            ]
            for i, j in enumerate(send[:h]):
                assert up[cuts[4 * i]] - pp[j] == pp[j + 3] - up[cuts[4 * i + 3]] == 4
                assert pp[j + 6] - pp[j] == 240
            if n == 8:
                # Continuing the short clock without its early marker.
                assert q[p][send[h] + 1 : send[h] + 4] == bytes([4, 0, 3])
                assert pp[send[h]] + 4 * (12 + 12 + 11) < 60 * (4 * h + 3)
            totals = extend(chart, q, {p: pp, u: up})
            if n == 14:
                pages += totals
    assert count == {27: 22, 26: 4} and pages == 57522
    print("P5 at U", dict(count), "release entries", pages)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
