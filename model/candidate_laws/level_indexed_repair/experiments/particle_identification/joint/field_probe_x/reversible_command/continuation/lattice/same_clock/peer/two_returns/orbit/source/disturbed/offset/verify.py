"""Rebuild each source history, its two passive readers and the purchase copies."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "protocol.py"))
PURCHASE = run_path(str(HERE.parents[3] / "read.py"))["purchase"]


def replay(lab, chart, key, *, second_y=False):
    """Use F's own P receipts to trigger funding. Return non-sink payments."""
    p, h, d, s, x, f, y = sites = lab["sites"]
    readers = (x, h)
    buyers = (p,)
    run = lab["runs"][key]
    assert set(run["bills"]) == {"before", "after"}
    key, size = key[:-1], int(key[-1])
    assert key in ("E30", "G43", "J33") and 1 <= size <= 3
    selected = chart[p][0][:size]

    stock = Counter({u: 321 if u in (p, h, d) else 1 for u in sites})
    hand, counts = Counter(), Counter()
    logs = defaultdict(bytearray)
    known = {u: Counter() for u in readers}
    marks = {u: [] for u in readers}
    plan = R["grants"](sites, key)
    if second_y:
        assert key == "E30"
        plan[32] = {y: 2}
    funded = Counter()
    extra = 0
    clock = Counter()
    lane = idle = 0

    def receive(v, i):
        u = chart[v][1][i]
        counts[v] += 1
        stock[v] += 1
        logs[v].append(3 + i)
        for r in readers:
            seen = known[r]
            seen[v] = counts[v] if v == r else max(seen[v], seen[u])
            if v in marks and v != r:
                marks[v].append(seen[v])
        if (u, v) in ((p, f), (p, h), (h, p), (p, s)):
            clock[v] += 1

    while idle < 2:
        pending = defaultdict(list)
        paid = False
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                paid = True
                k = hand[u]
                logs[u].append(k)
                hand[u] = (k + 1) % 3
                stock[u] -= 1
                v = chart[u][0][k]
                if v < 0:
                    stock[v] += 1
                else:
                    assert v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            assert len(slots) == len(set(slots))
            for i in sorted(slots):
                receive(v, i)

        if lane == f % 2 and clock[p] <= 104:
            t = clock[p]
            for u in (s, h, f):
                assert clock[u] == t + int(extra > 0 and u in selected)
            assert logs[f][-1] < 3
            for target, amount in plan.pop(t, {}).items():
                stock[target] += amount
                funded[target] += amount
            if t == 48:
                assert not extra and hand[p] == 0
                PURCHASE(chart, stock, hand, buyers, run["bills"]["before"])
                for v in selected:
                    assert stock[p] > 1
                    logs[p].append(hand[p])
                    stock[p] -= 1
                    hand[p] = (hand[p] + 1) % 3
                    receive(v, chart[v][1].index(p))
                    extra += 1
                PURCHASE(chart, stock, hand, buyers, run["bills"]["after"])
        idle = 0 if paid else idle + 1
        lane = 1 - lane

    assert clock[p] >= 104 and not plan and extra == size
    fast = {"E30": (0, 1), "G43": (1, 0), "J33": (1, 1)}[key]
    assert (funded[f], funded[y]) == (fast[0], fast[1] + int(second_y))
    assert (funded[s], funded[x]) == (int(key[2]), int(key[1]) - int(key[2]))
    assert run["marks"] == [marks[u] for u in readers]
    assert run["words"] == {str(u): w.hex() for u, w in logs.items()}
    assert stock[-1] == run["loss"] and all(stock[u] == 1 for u in stock if u >= 0)
    return counts.total()
