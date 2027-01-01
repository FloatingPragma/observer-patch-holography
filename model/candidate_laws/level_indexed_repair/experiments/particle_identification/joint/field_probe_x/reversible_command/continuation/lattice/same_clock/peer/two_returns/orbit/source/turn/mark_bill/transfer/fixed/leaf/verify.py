"""Payment and grant replay from the two-return assay with one remote payment."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PURCHASE = run_path(str(HERE.parents[3] / "verify.py"))["PURCHASE"]


def replay(lab, chart, key):
    p, h, d, s, x, f, y = sites = lab["sites"]
    if "/" in key:
        g, early = map(int, key.split("/"))
        budget, n, stops = 24, 1, {68}
    else:
        g, early, n = map(int, key)
        budget, stops = 1, {49, 54, 55, 68}
    assert 0 <= early <= budget
    size = (0, 1, 4)[n]
    run = lab["runs"][key]
    assert set(run["bills"]) == set(map(str, stops))
    stock = Counter({u: 321 if u in (p, h, d) else 1 for u in sites})
    hand, spent, counts = Counter(), Counter(), Counter()
    logs = defaultdict(bytearray)
    known = {r: Counter() for r in (h, y)}
    reports = {(y, h): [], (h, y): []}
    clock = Counter()
    b = []
    facts = {}

    def issue(u):
        assert stock[u] > 1
        c = hand[u]
        logs[u].append(c)
        stock[u] -= 1
        hand[u] = (c + 1) % 3
        spent[u] += 1
        return chart[u][0][c]

    def receive(v, slot):
        u = chart[v][1][slot]
        stock[v] += 1
        counts[v] += 1
        logs[v].append(3 + slot)
        for r, latest in known.items():
            latest[v] = counts[v] if v == r else max(latest[v], latest[u])
            if (v, r) in reports:
                reports[v, r].append(latest[v])
        if (u, v) == (h, p) or (u == p and v in (h, s, f)):
            clock[v] += 1

    idle = lane = 0
    while idle < 2:
        before = clock[p]
        paid = False
        pending = defaultdict(list)
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                paid = True
                v = issue(u)
                if v < 0:
                    stock[v] += 1
                else:
                    assert v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            assert len(slots) == len(set(slots))
            for slot in sorted(slots):
                receive(v, slot)

        t = clock[p]
        if before < t <= 80:
            assert t == before + 1 and spent[p] == 3 * t + (t > 49) * size
            assert spent[h] == spent[d] == 3 * t
            assert clock[h] == clock[s] == t + (t > 49 and n == 2)
            assert clock[f] == t + n * (t > 49)
            b.append(int(chart[p][1].index(f) in pending[p]))
            if t == 8:
                stock[f] += g
            if t == 48:
                stock[y] += early
            if t == 80:
                stock[y] += budget - early
            if t in stops:
                PURCHASE(chart, stock, hand, (p, d), run["bills"][str(t)])
                stops.remove(t)
            if t in (48, 49):
                facts[t] = (
                    {u: bytes(w) for u, w in logs.items() if u != y},
                    bytes(logs[y]),
                    tuple(reports[y, h]),
                    tuple(reports[h, y]),
                )
            if t == 49:
                for _ in range(size):
                    v = issue(p)
                    receive(v, chart[v][1].index(p))
            if t == 80:
                facts[t] = bytes(logs[p])
                facts["prefix"] = (
                    {u: bytes(w) for u, w in logs.items()},
                    tuple(reports[y, h]),
                    tuple(reports[h, y]),
                )
        idle = 0 if paid else idle + 1
        lane = 1 - lane

    assert clock[p] >= 80 and not stops and len(b) == 80
    assert run["words"] == {str(u): w.hex() for u, w in logs.items()}
    assert stock[-1] == run["loss"]
    assert all(n == 1 for u, n in stock.items() if u >= 0)
    assert run["marks"] == [reports[y, h], reports[h, y]]
    return counts.total(), facts, b
