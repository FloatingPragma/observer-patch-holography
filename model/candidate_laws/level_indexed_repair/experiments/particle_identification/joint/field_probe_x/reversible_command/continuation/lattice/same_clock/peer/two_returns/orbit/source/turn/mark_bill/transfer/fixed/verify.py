"""Rebuild every command, received mark, payment and purchase through clearance."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PURCHASE = run_path(str(HERE.parents[3] / "verify.py"))["PURCHASE"]


def replay(lab, chart, key):
    p, h, d, s, x, f, y = sites = lab["sites"]
    g, label, mode = int(key[0]), int(key[1]), key[2:]
    run = lab["runs"][key]
    readers = (y, h)
    buyers = (p, d)
    issued = Counter()
    receipts = Counter()
    seen_p = set()
    labels = {}
    grants = {}
    lengths = {}
    decisions = {}
    assert set(run["bills"]) == {"48", "49", "56", "64"}
    stock = Counter({u: 321 if u in (p, h, d) else 1 for u in sites})
    hand, counts = Counter(), Counter()
    logs = defaultdict(bytearray)
    known = {u: Counter() for u in readers}
    marks = {u: [] for u in readers}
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

        if lane == f % 2 and clock[f] <= 80:
            t = clock[f]
            assert t == clock[p] == clock[h] and logs[f][-1] < 3 and t > 0
            assert all(len(logs[u]) - counts[u] == 3 * t for u in (p, h, d))
            receipts[t] = counts[f]
            issued[t] = len(logs[f]) - counts[f]
            pc = counts[p]
            if pc > receipts.get(("P", t - 1), 0):
                arrival = logs[p][3 * t + receipts.get(("P", t - 1), 0) :]
                assert arrival and all(c >= 3 for c in arrival)
                if 3 + chart[p][1].index(f) in arrival:
                    seen_p.add(t)
            receipts["P", t] = pc
            if t in (48, 49, 56, 64):
                stops.add(t)
                PURCHASE(chart, stock, hand, buyers, run["bills"][str(t)])
            dose = (0, 0)
            if t == 8:
                dose = (g, 0)
            if t == 24:
                dose = (3 - label, label - 1)
            if t in (32, 40, 48, 56, 64):
                # Check the command from P's independently received payments and
                # the accounting identity at F, without using the recorded grants.
                missed = [j for j in range(t - 3, t + 1) if j not in seen_p]
                net = (issued[t] - issued[t - 8]) - (receipts[t] - receipts[t - 8])
                if len(missed) == 1 and stock[f] == 1:
                    labels[t] = (missed[0] % 4, 3 - net)
                if t in (32, 40) or (mode == "flip" and t in (48, 56)):
                    r, last = labels[t]
                    assert 1 <= last <= 3 and last == 1 + grants[str(t - 8)][1]
                    j = r if r else 4 - last
                    dose = (3 - j, j - 1)
                    decisions[t] = j
                elif (mode, t) in (("idle", 64), ("together", 48)):
                    dose = (2, 2)
                elif mode == "odd" and t in (48, 56):
                    dose = (1, 0) if t == 48 else (1, 2)
            if t in (48, 56, 64, 80):
                lengths[t] = (
                    {u: len(w) for u, w in logs.items()},
                    [len(marks[u]) for u in readers],
                )
            if any(dose):
                grants[str(t)] = list(dose)
                for target, amount in zip((f, y), dose, strict=True):
                    stock[target] += amount
                    funded[target] += amount
        idle = 0 if paid else idle + 1
        lane = 1 - lane
    assert clock[f] >= 80 and stops == {48, 49, 56, 64}
    assert run["grants"] == grants and funded.total() == g + 10
    assert run["marks"] == [marks[u] for u in readers]
    assert run["words"] == {str(u): w.hex() for u, w in logs.items()}
    assert stock[-1] == run["loss"] and all(stock[u] == 1 for u in stock if u >= 0)
    return counts.total(), labels, lengths, decisions
