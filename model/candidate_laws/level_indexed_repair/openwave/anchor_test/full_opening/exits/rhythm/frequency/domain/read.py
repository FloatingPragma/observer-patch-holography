"""Exhaust the double-rate test and the late work test at opening 1744."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
D, X, V = R["D"], R["X"], R["V"]


def project(hand, lane, slots):
    h = hand.copy()
    stock = [0, 240] + [0] * 36
    count = 0
    loaded = 0
    out = {11: bytearray(), 18: bytearray()}
    reports = []
    posts = 0
    last = 0
    date = 0
    states = {}
    t = 0
    cycle = None
    # Follow real service until all fixed readouts are determined.
    while len(out[11]) <= 420 or date < 168 or last < 420:
        if loaded and cycle is None:
            key = (lane, tuple(h), tuple(stock[2:]))
            now = (t, len(out[11]), len(reports), date, posts, *stock[:2])
            if key in states:
                before = states[key]
                cycle = before, now
                assert tuple(b - a for a, b in zip(before, now)) == (
                    14,
                    30,
                    5,
                    12,
                    15,
                    -6,
                    -6,
                )
            else:
                states[key] = now
        assert stock[1] >= 3 and (not loaded or stock[0] >= 3)
        incoming = [0] * 39
        parties = {11: [], 18: []}
        for u in range(lane, 38, 2):
            for _ in range(min(3, stock[u])):
                door = h[u]
                h[u] = (door + 1) % 3
                stock[u] -= 1
                v = D[u][door]
                incoming[v] += 1
                if v in parties:
                    parties[v].append(u)
                if u in out:
                    out[u].append(248 + door)
                    if u == 18:
                        date += 1
                    elif v == 18:
                        last = len(out[11])
                        reports.append([date, posts])
        for v in range(1 - lane, 38, 2):
            stock[v] += incoming[v]
        for v in (11, 18):
            out[v].extend(251 + j for j, u in enumerate(slots[v]) if u in parties[v])
        posts += incoming[11]
        count += incoming[0]
        if not loaded and count >= 2:
            loaded = count
            stock[0] += 240
        lane = 1 - lane
        t += 1
    pages = {str(k): w.hex() for k, w in out.items()}
    assert cycle is not None
    end, dates = coast(stock, h, lane, posts, date, reports)
    assert end == hand
    return loaded, pages, reports, cycle, dates


def coast(stock, h, lane, posts, date, reports):
    assert min(stock[:2]) >= 22
    # A complete turn needs at most 21 from each source ignoring all arrivals.
    skip = (min(stock[:2]) - 21) // 6
    assert skip >= 1
    dates = [*reports]
    for r in range(skip):
        dates.extend((d + 12 * (r + 1), c + 15 * (r + 1)) for d, c in reports[-5:])
    date += 12 * skip
    posts += 15 * skip
    for u in (0, 1):
        stock[u] -= 6 * skip
    while any(stock):
        for u in range(lane, 38, 2):
            k = min(stock[u], 3)
            stock[u] -= k
            for _ in range(k):
                v = D[u][h[u]]
                h[u] = (h[u] + 1) % 3
                if v < 38:
                    stock[v] += 1
                if v == 11:
                    posts += 1
                if u == 18:
                    date += 1
                if u == 11 and v == 18:
                    dates.append((date, posts))
        lane = 1 - lane
    return h, dates


def run_length(dates):
    hits = []
    for j, (i, c) in enumerate(dates):
        if j and (
            c - dates[j - 1][1] == 5
            or j >= 2
            and (dates[j - 1][1] - dates[j - 2][1], c - dates[j - 1][1]) == (4, 3)
        ):
            hits.append(i)
    best = streak = int(bool(hits))
    for x, y in zip(hits, hits[1:]):
        streak = 1 + streak if y - x == 6 else 1
        best = max(best, streak)
    return best, hits


def check():
    panels = R["archive"]()
    flip, cold, _ = panels[0]
    slots, h0, _ = X["initial"](1744, flip, cold)
    # On the blank these budgets return all doors. Order-independent clearance
    # lets us count them first even though 0 is funded later.
    for block in ([0, 1] * 6, [0] * 162, [1] * 162):
        assert X["replay"](h0, slots, block)[0] == h0
    actual = {}
    for flip, cold, panel in panels:
        order, h, turn = X["initial"](1744, flip, cold)
        assert h == h0
        for (p, a, b), (setup, trigger, pages, probe), reports in panel:
            if a == b == 240 and p:
                s, g = R["measuring"](pages, order, reports)
                result = (
                    trigger,
                    reports,
                    s,
                    g,
                    tuple(
                        sum(x >= 251 for x in bytes.fromhex(probe.get(str(v), "")))
                        for v in (13, 16)
                    ),
                )
                assert result == actual.setdefault(tuple(p), result)
    assert len(actual) == 114
    table = Counter()
    triggers = Counter()
    maxima = []
    found = {}
    streaks = Counter()
    for p in [(v,) for v in V] + list(product(V, repeat=2)):
        h, trace, _ = X["RUN"](D, slots, h0, p)
        trigger, pages, reports, cycle, dates = project(h, trace[-1][0], slots)
        maxima.append(cycle[0])
        sent, got = R["measuring"](pages, slots, reports)
        path = X["RUN"](D, slots, h, [26])[2][0]
        win = min(path.count(v) for v in (13, 16)) >= 3
        if p in actual:
            tr, native, s, g, probe = actual[p]
            assert list(map(tuple, dates)) == list(map(tuple, native))
            assert (trigger, sent, got) == (tr, s, g)
            assert probe == tuple(path.count(v) for v in (13, 16))
        a = R["regular"](2, sent, 30)
        b = R["regular"](2, got, 12)
        matched = [i for _, i in sent] == [i for _, i in got]
        table[win, a, b] += 1
        triggers[trigger] += 1
        best, hits = run_length(dates)
        if b:
            assert hits == [25, 37, 44, *range(49, 446, 6)]
        streaks[win, best] += 1
        assert b == (best >= 4) == (tuple(sorted(p)) == (34, 37))
        gaps = [y - x for (x, _), (y, _) in zip(got, got[1:])]
        assert (6 in gaps) == b
        if p == (25, 16):
            assert best == 3 and not win and hits[:5] == [17, 24, 30, 36, 48]
        if a or b:
            assert matched and a and trigger == 2
            word = bytes.fromhex(pages["11"])[294:420]
            marks = [x for _, x in reports[50:70]]
            found[p] = word, marks, sent, got, R["price"](h)
    assert streaks == {
        (False, 1): 1330,
        (True, 1): 64,
        (False, 0): 59,
        (False, 2): 21,
        (False, 3): 4,
        (True, 0): 2,
        (True, 67): 2,
    }
    print("Full release by probe success and longest six-issue run", dict(streaks))
    assert table == {
        (False, False, False): 1410,
        (False, True, False): 4,
        (True, False, False): 64,
        (True, True, False): 2,
        (True, True, True): 2,
    }
    assert triggers == {2: 1369, 3: 113}
    assert list(map(max, zip(*maxima)))[:4] == [105, 202, 33, 78]
    print("Counts by probe success, 11 double and 18 double", dict(table))
    assert set(found) == {
        p for u, v in ((17, 22), (22, 26), (20, 37), (34, 37)) for p in ((u, v), (v, u))
    }
    for p, q in [((17, 22), (22, 26)), ((20, 37), (34, 37))]:
        # Readings at the sender and the direct credit marks themselves agree.
        assert found[p][:3] == found[q][:3]
    for p, saving, start, second in [
        ((17, 22), 0, 5, 9),
        ((22, 26), 1, 4, 9),
        ((20, 37), 2, 1, 8),
        ((34, 37), 2, 1, 7),
    ]:
        assert found[p] == found[p[::-1]]
        word, marks, sent, got, q = found[p]
        assert q == saving
        assert [d for d, _ in got] == [
            12 * j + x for j in range(10, 14) for x in (start, second)
        ]
        print(p, "either order, saving", q, "first matched pulses", sent[:2], got[:2])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
