"""Replay ordinary settlement and P's extra turns from local receipts."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PURCHASE = run_path(str(HERE.parents[2] / "read.py"))["purchase"]


def replay(lab, chart, key, *, balance=False):
    """Check both registrations and all purchase copies. Count non-sink receipts."""
    p, h, d, s, x, f, y = sites = lab["sites"]
    fast, slow, mode = key
    assert slow in ("S", "X") and mode in ("0", "1")
    doses = {"F": (2, 0), "V": (1, 2), "Y": (0, 2), "W": (0, 1)}[fast]
    turns = set(range(32, 117, 12)) if mode == "1" else set()
    stops = (
        {j for end in turns | {128} for j in range(end - 8, end + 1)}
        if turns and not balance
        else set()
    )
    run = lab["runs"][key]
    assert set(run["bills"]) == set(map(str, stops))

    stock = Counter({u: 321 if u in (p, h, d) else 1 for u in sites})
    hand, spent, counts = Counter(), Counter(), Counter()
    logs = defaultdict(bytearray)
    # Propagate each reader's latest credit independently. The two registrations
    # have the same payments, and neither registration affects an issue.
    known = {r: Counter() for r in (h, x, y)}
    reports = {(x, h): [], (h, x): [], (y, h): [], (h, y): []}
    clock = Counter()
    carried = []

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
        if v == p:
            carried.append(tuple(known[r][u] for r in (h, x, y)))
        for r, latest in known.items():
            latest[v] = counts[v] if v == r else max(latest[v], latest[u])
            if (v, r) in reports:
                reports[v, r].append(latest[v])
        if (u, v) == (h, p) or (u == p and v in (h, s, f)):
            clock[v] += 1

    idle = lane = extra = 0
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

        # End of the intake containing P's next H receipt. Take the price
        # BEFORE an extra turn. Each mounted issue is delivered immediately.
        t = clock[p]
        if before < t <= 128:
            assert t == before + 1 and spent[p] == 3 * (t + extra)
            assert spent[h] == spent[d] == 3 * t
            assert all(clock[u] == t + extra for u in (h, s, f))
            if t == 8:
                stock[f] += doses[0]
                stock[y] += doses[1]
            if t == 16:
                stock[s if slow == "S" else x] += 1
            if t in stops:
                PURCHASE(chart, stock, hand, (p, d), run["bills"][str(t)])
                stops.remove(t)
            if t == 128:
                prefix = {u: bytes(w) for u, w in logs.items()}
                if balance:
                    stock[f] += 2 - doses[0]
                    stock[y] += 2 - doses[1]
                    stock[x if slow == "S" else s] += 1
            if t in turns:
                assert hand[p] == 0 and set(chart[p][0]) == {h, s, f}
                initial = stock[p]
                for _ in range(3):
                    v = issue(p)
                    receive(v, chart[v][1].index(p))
                assert hand[p] == 0 and stock[p] == initial - 3
                extra += 1
                turns.remove(t)
        idle = 0 if paid else idle + 1
        lane = 1 - lane

    assert clock[p] >= 128 and not turns and not stops
    assert extra == 8 * int(mode)
    assert run["record"]["words"] == {str(u): w.hex() for u, w in logs.items()}
    assert stock[-1] == run["record"]["loss"]
    assert all(n == 1 for u, n in stock.items() if u >= 0)
    assert run["marks"] == {
        name: [reports[leaf, h], reports[h, leaf]]
        for name, leaf in (("X", x), ("Y", y))
    }
    return counts.total(), prefix, tuple(carried)
