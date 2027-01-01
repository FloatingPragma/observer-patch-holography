"""Rebuild each source history, its two passive readers and the purchase copies."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
METER = run_path(str(HERE / "meter.py"))
PURCHASE = run_path(str(HERE.parents[1] / "read.py"))["purchase"]


def replay(lab, chart, key):
    """Use F's own P receipts to trigger funding. Return non-sink payments."""
    p, h, d, s, x, f, y = sites = lab["sites"]
    z, q, setting = int(key[0]), int(key[1]), key[2:]
    assert z in (0, 1) and q in range(8)
    slow = setting.startswith("slow")
    if slow:
        assert setting in {f"slow{i}" for i in range(4)}
    readers = (x if slow else y, h)
    buyers = (p, d) if slow else (d,)
    run = lab["runs"][key]
    assert set(run["bills"]) == {str(j) for j in range(44, 49)}

    stock = Counter({u: 321 if u in (p, h, d) else 1 for u in sites})
    stock[f] += q
    stock[y] += 3 * z
    hand, counts = Counter(), Counter()
    logs = defaultdict(bytearray)
    known = {u: Counter() for u in readers}
    marks = {u: [] for u in readers}
    plan = {}
    funded = Counter()
    stops = set()
    clock = Counter()
    lane = idle = 0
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
                u = chart[v][1][i]
                counts[v] += 1
                stock[v] += 1
                logs[v].append(3 + i)
                for r in readers:
                    seen = known[r]
                    seen[v] = counts[v] if v == r else max(seen[v], seen[u])
                    if v in marks and v != r:
                        marks[v].append(seen[v])
                if (u, v) in ((p, f), (p, h), (h, p)):
                    clock[v] += 1

        if lane == f % 2 and clock[f] <= 104:
            t = clock[f]
            assert t == clock[h] == clock[p] and logs[f][-1] < 3
            if t == 22:
                r = METER["read"](logs[f], chart[f][0], y)[0]
                plan = METER["grants"](f, y, r, "four" if slow else setting)
                if slow:
                    k = int(setting[-1])
                    for target, amount in ((s, k), (x, 3 - k)):
                        stock[target] += amount
                        funded[target] += amount
            if t in plan:
                target, amount = plan.pop(t)
                stock[target] += amount
                funded[target] += amount
            if 44 <= t <= 48:
                assert t not in stops
                assert all(logs[buyer].count(bytes(range(3))) == t for buyer in buyers)
                stops.add(t)
                PURCHASE(chart, stock, hand, buyers, run["bills"][str(t)])
        idle = 0 if paid else idle + 1
        lane = 1 - lane

    assert clock[f] >= 104 and not plan and stops == set(range(44, 49))
    assert funded[f] + funded[y] == 9 and funded[s] + funded[x] == 3 * int(slow)
    assert run["marks"] == [marks[u] for u in readers]
    assert run["words"] == {str(u): w.hex() for u, w in logs.items()}
    assert stock[-1] == run["loss"] and all(stock[u] == 1 for u in stock if u >= 0)
    return counts.total()
