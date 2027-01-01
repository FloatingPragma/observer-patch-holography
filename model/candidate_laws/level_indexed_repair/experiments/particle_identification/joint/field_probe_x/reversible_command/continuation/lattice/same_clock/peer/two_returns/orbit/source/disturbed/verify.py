"""Rebuild each source history, its two passive readers and the purchase copies."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "protocol.py"))
PURCHASE = run_path(str(HERE.parents[2] / "read.py"))["purchase"]


def replay(lab, chart, key):
    """Use F's own P receipts to trigger funding. Return non-sink payments."""
    p, h, d, s, x, f, y = sites = lab["sites"]
    readers = (x, h)
    buyers = (p,)
    run = lab["runs"][key]
    assert set(run["bills"]) == {str(j) for j in R["STOPS"]}

    stock = Counter({u: 321 if u in (p, h, d) else 1 for u in sites})
    hand, counts = Counter(), Counter()
    logs = defaultdict(bytearray)
    known = {u: Counter() for u in readers}
    marks = {u: [] for u in readers}
    plan = R["grants"](sites, key)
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
            for target, amount in plan.pop(t, {}).items():
                stock[target] += amount
                funded[target] += amount
            if t in R["STOPS"]:
                assert t not in stops
                assert all(logs[buyer].count(bytes(range(3))) == t for buyer in buyers)
                stops.add(t)
                PURCHASE(chart, stock, hand, buyers, run["bills"][str(t)])
        idle = 0 if paid else idle + 1
        lane = 1 - lane

    assert clock[f] >= 104 and not plan and stops == set(R["STOPS"])
    fast = {
        "U30": (18, 19),
        "W43": (19, 19),
        "E30": (0, 1),
        "G43": (1, 0),
        "J33": (1, 1),
    }.get(key, (len(R["SCHEDULES"].get(key[0], ())), 0))
    assert (funded[f], funded[y]) == fast
    assert (funded[s], funded[x]) == (int(key[2]), int(key[1]) - int(key[2]))
    assert run["marks"] == [marks[u] for u in readers]
    assert run["words"] == {str(u): w.hex() for u, w in logs.items()}
    assert stock[-1] == run["loss"] and all(stock[u] == 1 for u in stock if u >= 0)
    return counts.total()
