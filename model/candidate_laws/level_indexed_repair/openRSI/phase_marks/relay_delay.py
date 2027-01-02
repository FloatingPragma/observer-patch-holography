"""A collector interval at 10 and a return timed entirely at 23."""

from collections import Counter
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
METER = run_path(str(HERE / "balance_meter.py"))
T = METER["T"]
IDS = (19, 8, 21, 38, 23, 10, 3, 40)
CONE = (10, 34, 22, 34, 78, 112, 70, 26)
ENDS = (21, 48, 75, 98, 117, 125, 148, 175)
STARTS = (3, 9, 15, 20, 24, 26, 31, 37)
SINGLES = (1, 2, 7, 8, 13, 14, 16, 17, 23, 27, 30, 32, 33, 34, 35, 36, 38)
TRIPLE = (-3, -23, -42)


def records():
    assert tuple(T["P"]["IDS"]) == IDS
    base = METER["histories"]()
    words = {}
    for key, row in base.items():
        w = T["decode"](key, row[3])
        assert words.setdefault(key[0], w) == w
    assert Counter(k[0] for k in base) == {False: 72, True: 72}
    key = (True, 0, 0, 0, 113, 118)
    high = base[key][3]
    sample = T["load"](HERE / "all_balances.json.gz", METER["ALL"])
    (rows,) = [rows for k, rows in sample if tuple(k) == key]
    copies = []
    for d, j, cuts, continuation, _ in rows:
        if d == 37:
            assert cuts[IDS.index(10)] == j
            copies.append(
                tuple(
                    a[: 2 * n] + b
                    for a, n, b in zip(high, cuts, continuation, strict=True)
                )
            )
    assert len(copies) == 30 and len(set(copies)) == 1
    low = copies[0]
    for x, y, n in zip(high, low, CONE, strict=True):
        assert x[: 2 * n] == y[: 2 * n]
    return words, T["decode"](key, low)


def receipt_gaps(w, reverse):
    ten = w[10]
    r = [i for i, v in enumerate(ten, 1) if v > 0]
    singles = {
        j: (ten[a - 1], ten[b - 1])
        for j, (a, b) in enumerate(zip(r, r[1:]), 1)
        if ten[a : b - 1] == TRIPLE
    }
    assert tuple(singles) == SINGLES
    x, y, z = (23, 3), (3, 23), (23, 23)
    assert (singles[1], singles[2], singles[7]) == (x, y, y if reverse else z)
    assert set(singles.values()) == ({x, y} if reverse else {x, y, z})
    guards = []
    for j, k in zip(STARTS, ENDS, strict=True):
        a, b = r[j - 1 : j + 1]
        assert (a, b) == (k - 6, k + 1) and ten[a : b - 1] == TRIPLE * 2
        guards.append((ten[a - 1], ten[b - 1]))
    assert guards == (
        [z, y, y, y, z, y, x, x] if reverse else [x, (3, 3), y, x, x, z, x, x]
    )
    for u in (3, 23):
        pulses = [i for i, v in enumerate(w[u]) if v == 10]
        for k in (75, 125):
            n = ten[:k].count(-u)
            assert n == (20 if k == 75 else 33)
            a, b = pulses[n - 2 : n]
            middle = () if k == 75 or u == 3 else ((-38,) if reverse else (38, -38))
            tail = -42 if u == 3 else -40
            assert w[u][a : b + 1] == (10, *middle, tail, 10)


def tickets(w):
    names, sends = {}, {}
    for u, seq in w.items():
        counts = Counter()
        for j, v in enumerate(seq, 1):
            counts[v] += 1
            name = (u, -v, counts[v]) if v < 0 else (v, u, counts[v])
            names[u, j] = name
            if v < 0:
                sends[name] = j
    for u, seq in w.items():
        for j, v in enumerate(seq, 1):
            if v > 0:
                assert names[u, j] in sends
        for v in w:
            assert seq.count(-v) == w[v].count(u)
    return names, sends


def check_path(w, high):
    names, sends = tickets(w)
    stop, end = (83, 118) if high else (81, 115)
    assert names[23, 77] == names[10, 111] == (23, 10, 13)
    assert names[23, 82] == names[10, end] == (23, 10, 14)
    assert names[23, 78] == names[38, 31] == (23, 38, 13)
    assert names[38, 34] == names[23, stop] == (38, 23, 6)
    assert (
        names[10, 116 if high else 118] == names[23, 81 if high else 83] == (10, 23, 31)
    )
    assert w[38][30:34] == (23, -42, 21, -23)
    assert sum(1 if v > 0 else -1 for v in w[38][:30]) == 0
    assert [sum(v > 0 for v in w[10][:j]) for j in (111, end)] == [24, 25]
    assert [sum(v > 0 for v in w[23][:j]) for j in (77, 82)] == [39, 41]
    assert w[10][110:end] == (23,) + TRIPLE * (2 if high else 1) + (23,)
    stock = 1 + (103 if high else 66)
    for u, word in w.items():
        start = stock if u == 10 else 1
        assert start + sum(1 if v > 0 else -1 for v in word) == 1
    at_111 = stock + sum(1 if v > 0 else -1 for v in w[10][:111])
    assert at_111 == (41 if high else 4)
    # Follow every incoming edge and every earlier local entry recursively.
    past = set()
    stack = [(38, 34)]
    while stack:
        u, j = stack.pop()
        if (u, j) in past:
            continue
        past.add((u, j))
        if j > 1:
            stack.append((u, j - 1))
        v = w[u][j - 1]
        if v > 0:
            stack.append((v, sends[names[u, j]]))
    assert past == {
        (u, j) for u, n in zip(IDS, CONE, strict=True) for j in range(1, n + 1)
    }
    assert len(past) == 386
    return names


def delayed(high, low):
    digest = "015d61c2152ac278b51e9b632c46aefff0b5def893b2bace691973cdee08e5dc"
    ((key, marks, trials),) = T["load"](HERE / "delay_trials.json.gz", digest)
    assert key == [True, 0, 0, 0, 113, 118]
    assert marks == [12, 32, 20, 32, 79, 114, 69, 26]
    assert [n for n, raw, final in trials] == list(range(38))
    original = trials[-1][1]
    ends = [set() for _ in IDS]
    for n, raw, final in trials:
        assert all(t.startswith(s) for s, t in zip(raw, final, strict=True))
        for i, (a, b, j, k) in enumerate(zip(raw, original, marks, CONE, strict=True)):
            r = 2 * max(j, k)
            assert len(a) >= r and a[:r] == b[:r]
            ends[i].add(final[i])
        w, z = T["decode"](key, raw), T["decode"](key, final)
        if n == 0:
            assert w == low
        if n == 37:
            assert w == z == high
        names, sends = tickets(w)
        assert sends[38, 23, 6] == 34
        assert names[23, 81 if n < 2 else 83] == (38, 23, 6)
        assert sends[23, 10, 14] == (83 if n == 1 else 82)
        assert names[10, (115, 118, 117, 118)[min(n, 3)]] == (23, 10, 14)
        assert w[10][110:114] == (23,) + TRIPLE
        if n == 1:
            assert w[10][114:118] == (-3, 3, -23, 23)
        else:
            k = min(n, 3)
            assert w[10][114 : 115 + k] == TRIPLE[:k] + (23,)
        assert 1 + 66 + sum(1 if a > 0 else -1 for a in w[10][:114]) == 1
        for u in IDS:
            assert Counter(z[u]) == Counter(high[u])
            assert (
                1 + (66 + n if u == 10 else 0) + sum(1 if a > 0 else -1 for a in w[u])
                == 1
            )
    assert [len(v) for v in ends] == [1, 5, 1, 3, 13, 38, 9, 1]
    print("38 choices after 114, same two final detector books. Return crosses at two.")
    return marks


def common_prefixes(trials):
    # Match an event only once its local past and the past of its payer match.
    # Both arms admit 66 at the start. The new decision follows 10[114].
    (a, names), (b, _) = trials
    common = set()
    while True:
        before = len(common)
        for u in IDS:
            for j, (x, y) in enumerate(zip(a[u], b[u]), 1):
                if x != y or (u == 10 and j > 114):
                    break
                if x > 0 and names[u, j] not in common:
                    break
                common.add(names[u, j])
        if before == len(common):
            assert len(common) == 230 and (38, 23, 6) in common
            return common


def calendars(trials, marks, stable_return):
    # Each vertex is the dispatch time, except on tickets to 10 where we
    # store the arrival. Match the two histories before assigning any dates.
    common = common_prefixes(trials)
    if not stable_return:
        common.remove((38, 23, 6))
    edges, anchors, calendars = {}, {}, []
    scale = 10000
    for i, (w, names) in enumerate(trials):
        ticket = {k: (-1 if name in common else i, *name) for k, name in names.items()}
        calendars.append(ticket)
        for u, seq in w.items():
            for j in range(1, len(seq) + 1):
                s = ticket[u, j]
                edges.setdefault(s, set())
                if j > 1:
                    edges[s].add(ticket[u, j - 1])
        # Even a separation of all pre-cut payments from later ones can be met.
        for u, j in zip(IDS, marks, strict=True):
            if u != 10:
                edges[ticket[10, 114]].add(ticket[u, j])
                if (u, j + 1) in ticket:
                    edges[ticket[u, j + 1]].add(ticket[10, 114])
        end = 118 if i else 115
        g = (28 if stable_return else 58) if i else 40
        for j in range(1, len(w[10]) + 1):
            if j <= 114:
                t = 4 * (j - 111)
            elif j >= end:
                t = g + 10 * (j - end)
            else:
                t = 12 + (4 if stable_return else 6) * (j - 114)
            assert anchors.setdefault(ticket[10, j], t * scale) == t * scale
        anchors[ticket[23, 78]] = scale - 1
        anchors[ticket[38, 34]] = (34 if stable_return else 63 if i else 35) * scale - 2

    points = sorted(anchors, key=anchors.get)
    for a, b in zip(points, points[1:]):
        edges[b].add(a)
    order = list(TopologicalSorter(edges).static_order())
    assert len(order) == 371 + 239 - len(common)
    value = min(anchors.values()) - scale
    values = {}
    for name in order:
        new = anchors.get(name, value + 4)
        assert new >= value + 4
        values[name] = value = new
    times = []
    for i, ((w, _), ticket) in enumerate(zip(trials, calendars, strict=True)):
        t = {
            (u, j): values[s] - (s[2] == 10) + (w[u][j - 1] > 0)
            for (u, j), s in ticket.items()
        }
        times.append(t)
        for u, seq in w.items():
            assert all(t[u, j] < t[u, j + 1] for j in range(1, len(seq)))
        arrivals = {s: t[u, j] for (u, j), s in ticket.items() if w[u][j - 1] > 0}
        for (u, j), s in ticket.items():
            if s[1] == u and s[2] != 42:
                assert arrivals[s] == t[u, j] + 1
        end, stop = (118, 83) if i else (115, 81)
        assert t[23, 78] - t[23, 77] == scale
        g = t[10, end] - t[10, 111]
        e = t[23, stop] - t[23, 78]
        assert g == t[23, 82] - t[23, 77]
        margin = t[23, stop] - t[23, 82]
        assert margin > 0 if i else margin < 0
        assert e == g - scale + margin == t[38, 34] - t[38, 31] + 2
        assert t[10, 114] - t[10, 111] == 12 * scale
        if i:
            tau = t[10, 117] - t[10, 114]
            assert tau == (12 if stable_return else 18) * scale
        expected = ((40, 33), (28, 33)) if stable_return else ((40, 34), (58, 62))
        assert (g, e) == tuple(n * scale for n in expected[i])
        print(
            "High funding",
            bool(i),
            "stable return",
            stable_return,
            "gap and return",
            expected[i],
        )
    for u, k in zip(IDS, marks, strict=True):
        assert all(times[0][u, j] == times[1][u, j] for j in range(1, k + 1))
        for t in times:
            assert t[u, k] <= t[10, 114]
            if (u, k + 1) in t:
                assert t[u, k + 1] > t[10, 114]


def check():
    words, low = records()
    for priority, w in words.items():
        receipt_gaps(w, priority)
    high = words[True]
    assert high[10][:114] == low[10][:114] and high[23][:80] == low[23][:80]
    marks = delayed(high, low)
    # The early and deferred H payments match. The native acquisition
    # rechecks these two archived probes immediately after the late grant.
    archive = T["load"](HERE / "all_balances.json.gz", METER["ALL"])
    key, samples = archive[1]
    answers = {}
    for d, j, _, x, y in samples:
        if d == 0 and j in (114, 117):
            a, b = T["decode"](key, x), T["decode"](key, y)
            answers[j] = METER["balance"](a[3], a[23], b[3])
    assert answers == {114: 38, 117: 35}
    windows = [
        METER["E"]["window"](high, (40, 23, 10), i, i + 3) for i in range(1, 22, 3)
    ]
    assert all(a < b for a, b in windows)
    assert all(b < c for (_, b), (c, _) in zip(windows, windows[1:]))
    assert sum(a < 114 < 117 < b for a, b in windows) == 1
    trials = [(low, check_path(low, False)), (high, check_path(high, True))]
    for stable in (False, True):
        calendars(trials, marks, stable)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
