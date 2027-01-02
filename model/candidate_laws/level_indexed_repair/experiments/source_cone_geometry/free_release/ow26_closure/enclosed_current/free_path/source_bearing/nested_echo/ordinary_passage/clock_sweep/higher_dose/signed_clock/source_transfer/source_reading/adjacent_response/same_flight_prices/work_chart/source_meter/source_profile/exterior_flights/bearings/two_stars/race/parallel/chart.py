"""Compare an inferred timing chart with local books. No dates from the service loop."""

from collections import Counter, defaultdict
from heapq import heappop, heappush


def forecast(roster, sink, stock, hand, mode, D=2, flight=1, period=None):
    """D is the price of one flight plus one idle turn. Charge one phase at each station."""
    launch = 52 if mode.startswith("52") else 35
    plan = mode.removeprefix("52")
    W = 2 * D if period is None else period
    s, h = stock.copy(), hand.copy()
    ready = Counter()
    words = defaultdict(bytearray)
    issues = defaultdict(list)
    receipts = defaultdict(list)
    todo = []
    batches = defaultdict(list)

    def event(t, u, kind, arg=None):
        key = t, u, kind
        if key not in batches:
            heappush(todo, key)
        batches[key].append(arg)

    s[launch] += 1
    event(0, launch, 1)
    while todo:
        t, u, kind = heappop(todo)
        args = batches.pop((t, u, kind))
        if kind == 0:
            for slot in sorted(args):
                words[u].append(3 + slot)
                receipts[u].append(t)
                s[u] += 1
            if u == 35 and len(receipts[u]) == 1 + (launch == 52):
                s[u] += {"twin": 1, "burst": 3}.get(plan, 0)
            if s[u] > 1:
                event(max(ready[u], t + D - flight), u, 1)
        elif s[u] > 1 and t >= ready[u]:
            ready[u] = t + W
            for _ in range(min(3, s[u] - 1)):
                i = h[u]
                words[u].append(i)
                issues[u].append(t)
                h[u] = (i + 1) % 3
                s[u] -= 1
                v = roster[u][0][i]
                if v != sink:
                    event(t + flight, v, 0, roster[v][1].index(u))
            if u == 35 and len(issues[u]) == 2 and plan == "late":
                s[u] += 1
            if s[u] > 1:
                event(ready[u], u, 1)
    return {str(u): w.hex() for u, w in words.items()}, issues, receipts
