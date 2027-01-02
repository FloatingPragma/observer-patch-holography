"""A one-unit deadline visible at 3 even with the local funding labels fixed."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "enclosed.py"))
T = E["T"]
D = run_path(str(HERE / "doors.py"))
IDS, LINKS = D["IDS"], D["LINKS"]
CUTS = (175, 176, 178, 179, 180, 180)
ENDS = (21, 48, 75, 98, 117, 125, 148, 175)
ARCHIVE = "c59c5f0588b2253307e1525b20bf6a328a86979926470a04dd56f29641979e82"


def check_words(w, grants):
    for u, row in w.items():
        assert sum(1 if x < 0 else -1 for x in row) == grants * int(u == 10)
        for v in w:
            assert row.count(-v) == w[v].count(u)


def installed(start, pr, delay=None):
    """Independent service ordered by receipts. Origin at the first funded visit."""
    hands = list(start)
    slots = D["PLAN"]["slots"](pr)
    words = {v: [] for v in IDS}
    extra = [0] * 8
    extra[5] = 102
    idle = 0
    waiting = []
    i = 0
    marks = []
    while idle < 2 or delay == i:
        assert i < 500
        waiting.append(len(words[10]))
        if i == delay:
            extra[5] += 1
            idle = 0
        incoming = [[] for u in IDS]
        paid = False
        for j in range(1 - i % 2, 8, 2):
            for _ in range(min(extra[j], 3)):
                paid = True
                v = LINKS[j][hands[j]]
                hands[j] = (hands[j] + 1) % 3
                extra[j] -= 1
                words[IDS[j]].append(-IDS[v] if v < 8 else -42)
                if v < 8:
                    assert v % 2 != j % 2
                    incoming[v].append(IDS[j])
        for j, mail in enumerate(incoming):
            if mail:
                assert len(mail) == len(set(mail))
                ordered = tuple(sorted(mail, key=slots[IDS[j]].index))
                if IDS[j] == 3 and len(words[3]) >= 110:
                    marks.append(ordered)
                words[IDS[j]].extend(ordered)
                extra[j] += len(ordered)
        idle = 0 if paid else idle + 1
        i += 1
    assert not any(extra)
    waiting.append(len(words[10]))
    return {v: tuple(z) for v, z in words.items()}, waiting, marks


def outcomes(w):
    # C is the collector issue, X is 10's 48th to 3, Y is 8's ninth to 3,
    # Z is the nineteenth issue from 3 to 8.
    assert set(w[10][178:180]) == {23, -42}
    assert w[3][110:113] in ((10, -8, 8), (8, 10, -8), (10, 8, -8), (8, -8, 10))
    assert w[3][:110].count(10) == 47 and w[3][:110].count(8) == 8
    assert w[3][:110].count(-8) == 18
    assert w[8][52:55] in ((3, 21, -3), (21, 3, -3), (21, -3, 3))
    assert w[8][:52].count(3) == 18 and w[8][:52].count(-3) == 8
    # At 3, 8 and 10 respectively. Same ordinals in every branch.
    pos = w[3][110:113].index(-8)
    before = w[8][52:55].index(3) < w[8][52:55].index(-3)
    assert before == (w[3][110:113] == (10, -8, 8))
    return (w[10][178] == -42, pos, before)


def order_restricted(w, omitted=3):
    """Project the causal order of all eight books after transitive closure."""
    from graphlib import TopologicalSorter

    deps = {}
    issues = {}
    receipts = {}
    for u in IDS:
        counts = Counter()
        for j, s in enumerate(w[u], 1):
            event = u, j
            deps[event] = [] if j == 1 else [(u, j - 1)]
            counts[s] += 1
            if s < 0:
                issues[u, -s, counts[s]] = event
            else:
                receipts[s, u, counts[s]] = event
    for key, event in receipts.items():
        deps[event].append(issues[key])
    labels = [v for v in deps if v[0] != omitted]
    masks = {v: 1 << i for i, v in enumerate(labels)}
    past = {}
    for v in TopologicalSorter(deps).static_order():
        bits = 0
        for p in deps[v]:
            bits |= past[p] | masks.get(p, 0)
        past[v] = bits
    return labels, {v: past[v] for v in labels}


def changes(first, second):
    nodes, left = order_restricted(first)
    other, right = order_restricted(second)
    assert nodes == other

    def added(a, b):
        return {
            v: [u for j, u in enumerate(nodes) if (a[v] & ~b[v]) >> j & 1]
            for v in a
            if a[v] & ~b[v]
        }

    return added(left, right), added(right, left)


def cuts_at_19(immediate, cleared, pr):
    # Same contacts at all seven exterior observers. Restore the missing
    # worker before taking the closure, then project to the common domain.
    extra, missing = changes(immediate, cleared)
    assert not missing
    assert extra == {
        v: [(10, j) for j in (179, 180, 181)]
        for v in ((8, 55), (8, 56), (19, 19), (19, 20))
    }
    for w, last, short in ((immediate, 181, 181), (cleared, 178, 177)):
        assert w[19][18] == 8 and sum(x > 0 for x in w[19][:19]) == 10
        assert E["window"](w, (19, 8, 3, 10), 1, 10) == (49 + pr, short)
        assert E["window"](w, (19, 8, 21, 38, 23, 10), 1, 10) == (65, 178)
        ids, past = order_restricted(w)
        span = [
            j
            for u, j in ids
            if u == 10
            and (past[u, j] >> ids.index((19, 1)) & 1)
            and (past[19, 19] >> ids.index((u, j)) & 1)
        ]
        assert span == list(range(49 + pr, last + 1))
        for v in extra:
            assert not any((past[u] >> ids.index(v)) & 1 for u in extra[v])


def sweep(start, pr, low, high, arms):
    cuts_at_19(arms[4], arms[5], pr)
    base, waiting, _ = installed(start, pr)
    assert base == low
    assert waiting[-8:] == [180] * 8 and waiting[-9] < 180
    assert sorted({t for t in waiting if t >= 175}) == [175, 176, 178, 179, 180]
    classes = Counter()
    for d, t in enumerate(waiting):
        w, steps, marks = installed(start, pr, d)
        if t == 180:
            assert len(steps) % 2 == 0
        cls = 0 if t <= 176 else 1 if t <= 179 else 2 if d < len(waiting) - 6 else 3
        assert w == arms[(0, 2, 4, 5)[cls]]
        assert (w == high) == (cls == 0)
        assert (w[10][178] == -42) == (t <= 176)
        if cls < 2:
            assert marks == [(10,), (8,)]
        elif cls == 2:
            assert marks == [((10, 8) if pr else (8, 10))]
        else:
            assert marks == [(8,), (10,)]
        classes[cls] += 1
    assert classes == Counter({0: 93, 1: 2, 2: 2, 3: 6})
    print("Reversed", pr, "cut counts in order", sorted(classes.items()))


def check():
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    data = D["loads"](HERE / "last_unit.json.gz", ARCHIVE)
    table = {tuple(key): w for key, w in data}
    assert len(data) == len(table) == 144
    seen = Counter()
    for r, q in zip(panel, drives, strict=True):
        if r[2] != r[3]:
            continue
        pr = r[0]
        start = []
        for a, b in zip(r[7], q[0], strict=True):
            issues = [z for z in bytes.fromhex(a + b) if z < 3]
            start.append((issues[-1] + 1) % 3)
        start = tuple(start)
        assert D["number"](start) == (640, 1) and D["forest"](start)
        low, high = (T["decode"](r, q[j]) for j in (2, 3))
        check_words(low, 102)
        check_words(high, 103)
        assert low[10][:178] == high[10][:178] and low[10][178:180] == (23, -42)
        assert high[10][178:180] == (-42, 23)
        assert len(low[10]) == 180 and len(high[10]) == 185
        assert low[40] == high[40][:42] and len(low[40]) == 42
        assert low[19] == high[19]
        actual = E["read"](high[10])
        for k in ENDS:
            assert high[10][k - 6 : k] == (-3, -23, -42) * 2
            for j in (k - 3, k):
                assert (
                    sum(1 if x > 0 else -1 for x in low[10][:j]) + 103
                    == actual[j - 1][0] - 1
                )
        for i in range(1, 19, 3):
            assert E["window"](low, (40, 23, 10), i, i + 3) == E["window"](
                high, (40, 23, 10), i, i + 3
            )
        assert E["window"](low, (40, 23, 10), 19, 21) == (169, 174)
        arms = [T["decode"](r, ab) for ab in table.pop(tuple(r[:6]))]
        assert len(arms) == len(CUTS)
        signature = []
        for t, w in zip(CUTS, arms, strict=True):
            assert w[10][:t] == low[10][:t]
            check_words(w, 103)
            assert all(Counter(w[u]) == Counter(high[u]) for u in w)
            assert all(w[u] == high[u] for u in w if u not in (10, 3, 8))
            signature.append(outcomes(w))
        assert arms[0] == arms[1] == high and arms[2] == arms[3]
        assert [u for u in IDS if arms[0][u] != arms[2][u]] == [10]
        assert [u for u in IDS if arms[4][u] != arms[5][u]] == [3]
        assert [u for u in IDS if arms[2][u] != arms[4][u]] == [8, 3]
        assert signature == [(True, 1, True)] * 2 + [(False, 1, True)] * 2 + [
            (False, 2, False),
            (False, 1, False),
        ]
        key = (pr, start, tuple(tuple(w.items()) for w in [low, high, *arms]))
        if key not in seen:
            sweep(start, pr, low, high, arms)
        seen[key] += 1
    assert not table and len(seen) == 2 and set(seen.values()) == {72}
    print("Both priorities, settings", sorted(seen.values()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
