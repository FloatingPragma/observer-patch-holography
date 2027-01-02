"""Contact sequences on the two enclosures of the 104 contrast."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SKY = HERE.parents[1] / "experiments/tidal_shape/registration/sky"
T = run_path(str(SKY / "triple.py"))
bound = run_path(str(HERE / "many.py"))["bound"]


def read(word):
    stock = 1 + 103
    labels = []
    for v in word:
        stock += 1 if v > 0 else -1
        assert stock >= 1
        labels.append((stock, v))
    assert stock == 1
    return labels


def window(w, path, i, j):
    ends = [n + 1 for n, v in enumerate(w[path[0]]) if v > 0]
    # Include the first incoming signal reaching the funded site and
    # the last returning dispatch from it. Both are local contacts.
    a = T["after"](w, path, ends[i - 1])
    b = 1 + T["before"](w, path[::-1], ends[j - 1])
    assert w[path[-1]][a - 1] == path[-2] and w[path[-1]][b - 1] == -path[-2]
    return a, b


def schedule(w, steady):
    # Integer times. Each consecutive signed event and each internal
    # flight requires at least 1. Free handling everywhere else.
    edges = defaultdict(list)
    indegree = {}
    targets = {}

    def edge(a, b):
        edges[a].append(b)
        indegree[b] = indegree.get(b, 0) + 1

    pairs = {}
    for u, seq in w.items():
        ordinals = Counter()
        for j, v in enumerate(seq, 1):
            e = u, j
            indegree.setdefault(e, 0)
            if j > 1:
                edge((u, j - 1), e)
            if not steady and u == 10:
                targets[e] = 10000 * (j - 49) + 2500
            if v == -42:
                continue
            ordinals[v] += 1
            contact = (u, -v, ordinals[v]) if v < 0 else (v, u, ordinals[v])
            if contact in pairs:
                f = pairs.pop(contact)
                edge(e, f) if v < 0 else edge(f, e)
            else:
                pairs[contact] = e
    assert not pairs
    receipts = [(19, j) for j, v in enumerate(w[19], 1) if v > 0]
    assert len(receipts) == 10
    if steady:
        targets.update((e, 100000 * j) for j, e in enumerate(receipts))
    else:
        targets[receipts[0]] = 0
        targets[receipts[-1]] = 1325000
    ready = deque(x for x, v in indegree.items() if v == 0)
    dates = defaultdict(lambda: -10000000)
    seen = 0
    while ready:
        x = ready.popleft()
        seen += 1
        if x in targets:
            assert dates[x] <= targets[x], (x, dates[x], targets[x])
            dates[x] = targets[x]
        for v in edges[x]:
            dates[v] = max(dates[v], dates[x] + 1)
            indegree[v] -= 1
            if not indegree[v]:
                ready.append(v)
    assert seen == len(indegree)
    assert all(dates[e] == t for e, t in targets.items())
    assert all(dates[v] > dates[x] for x in edges for v in edges[x])
    t = [dates[e] for e in receipts]
    return Q(t[1] - t[0], t[-1] - t[0]), Q(t[7] - t[1], t[-1] - t[0])


def check():
    groups = Counter()
    calendars = {}
    sectors = {}
    rowset = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](SKY / "drives.json.gz", T["DRIVES"])
    for r, q in zip(rowset, drives, strict=True):
        w = T["decode"](r, q[3])
        u = 10 if r[2] == r[3] else 3
        for i, seq in w.items():
            assert sum(1 if v < 0 else -1 for v in seq) == 103 * (i == u)
            for j in w:
                assert seq.count(-j) == w[j].count(i)
        labels = read(w[u])
        assert len(set(labels[:183])) == 183
        assert len(labels) == (185 if u == 10 else 183)
        if u == 10:
            assert sectors.setdefault(r[0], labels) == labels
            assert labels[179] == labels[183] == (2, 23)
            assert labels[178] == labels[184] == (1, -42)
            p19, p40 = (19, 8, 3, 10), (40, 23, 10)
        else:
            p19, p40 = (19, 8, 3), (40, 23, 10, 3)
        for path in (p19, p40):
            b = path[0]
            lo, hi = window(w, path, 1, len([v for v in w[b] if v > 0]))
            known = labels[lo - 1 : hi]
            assert len(known) == len(set(known))
            assert len({(x, v > 0) for x, v in known}) < len(known)
            groups[u, b, r[0], lo, hi] += 1
        if u != 10:
            continue
        assert T["P"]["IDS"][0] == 19
        raw = bytes.fromhex(q[3][0])
        assert len(raw) == 20 and raw[1:19] == raw[1:7] * 3
        assert all((d >= 3) == (j % 2 == 0) for j, d in enumerate(raw))
        assert window(w, p19, 2, 10) == (49 + int(r[0]), 181)
        assert window(w, p19, 2, 8) == (49 + int(r[0]), 150)
        region = labels[6:183]
        issues = [p for p in region if p[1] < 0]
        assert len(issues) == 137
        assert len(set(y for x, y in issues)) == 3
        assert len(set(issues)) == 137
        # Date witnesses are checked per book without a common-prefix policy.
        assert schedule(w, True) == (Q(1, 9), Q(2, 3))
        ratios = schedule(w, False)
        assert ratios[0] < Q(7, 100) and ratios[1] > Q(69, 100)
        calendars[r[0]] = ratios
    assert groups == {
        k: 72
        for p in (False, True)
        for k in (
            (10, 19, p, 49 + p, 181),
            (10, 40, p, 7, 183),
            (3, 19, p, 18 + p, 181),
            (3, 40, p, 19 - p, 183),
        )
    }
    assert sectors[True] != sectors[False]
    print("Source, receiver, reversed, first and last contacts", groups, flush=True)
    print("Two ratios on 19's receipts in the uneven control", calendars)
    assert Q(184, 185) * Q(265, 2) < 132
    for n in (101, 102, 132, 133, 137, 163, 164, 165, 166, 177):
        print(n, "hundredths of pi, rounded down", int(100 * bound(n)))
    for n in (132, 133):
        assert 1 - bound(n) / 132 < Q(7, 100)
        assert bound(n - 31) / 132 > Q(69, 100)
        assert bound(n - 31) * Q(9, 6) > 138
        assert bound(n - 31, Q(1, 500)) * Q(9, 6) > 137
        assert bound(n, Q(1, 500)) > 132 * Q(92, 100)
    assert bound(177, Q(1, 50)) > Q(15628, 100) and bound(177) > Q(16766, 100)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
