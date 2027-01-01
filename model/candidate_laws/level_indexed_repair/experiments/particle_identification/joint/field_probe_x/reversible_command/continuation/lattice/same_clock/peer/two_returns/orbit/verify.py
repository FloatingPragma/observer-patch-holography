"""Independent payment replay and local recurrence proof for the two door orders."""

from collections import Counter, defaultdict
from itertools import product


def replay(chart, sites, run, q, z, order, fired=None):
    """Independent settlement through the collector with payments in both books."""
    p, h, d, s, x, f, y = sites
    stock = Counter({u: 321 if u in (p, h, d) else 1 for u in sites})
    stock[f] += q
    stock[y] += 3 * z
    grants = {16 * i: f if c.upper() == "F" else y for i, c in enumerate(order, 1)}
    if order == "auto":
        assert fired in (True, False)
        grants = {37: f, 53: f, 69: y, 85: y}
        if fired:
            grants[21] = f
    hand = Counter()
    logs = defaultdict(bytearray)
    idle = lane = t = 0
    funded = []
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
                stock[v] += 1
                logs[v].append(3 + i)
                if v == f and chart[v][1][i] == p:
                    t += 1
        if lane == f % 2 and t in grants:
            assert logs[f][-1] < 3
            stock[grants[t]] += 1 if order == "f" or t == 21 else 2
            funded.append(t)
        idle = 0 if paid else idle + 1
        lane = 1 - lane
    assert funded == sorted(grants)
    assert {str(u): w.hex() for u, w in logs.items()} == run["words"]
    assert stock[-1] == run["loss"] and max(v for k, v in stock.items() if k >= 0) == 1


def cycles(chart, sites):
    """Quotient all cleared states by the residue. Bound every tested transient."""
    p, _, d, _, _, f, y = sites
    a, b = chart[f][0], chart[y][0]
    assert sorted(a) == sorted((p, d, y)) and sorted(b) == [-1, -1, f]

    def phase(state):
        q, t, i, k = state
        return (q + 3 * t + i - 3 * (y in a[:i]) + 3 * k - (f in b[:k])) % 8

    def step(state):
        q, t, i, k = state
        send = [b[(k + r) % 3] for r in range(min(3, t))]
        income = 2 + (f in send)
        answer = [a[(i + r) % 3] for r in range(min(3, q + income))]
        nxt = (
            q + income - len(answer),
            t - len(send) + (y in answer),
            (i + len(answer)) % 3,
            (k + len(send)) % 3,
        )
        assert phase(nxt) == (phase(state) + 2) % 8
        return nxt, (p in answer, d in answer)

    states = set(product([0], range(2), range(3), range(3)))
    for n in (10, 8):
        nxt = {step(s)[0] for s in states}
        assert nxt <= states and len(nxt) == n
        states = nxt
    assert {step(s)[0] for s in states} == states
    assert {phase(s) for s in states} == set(range(8))

    def transient(state):
        for j in range(13):
            if state in states:
                return j
            state = step(state)[0]
        raise AssertionError(state)

    assert (
        max(transient((q, 3 * z, 0, 0)) for q, z in product(range(8), range(2))) == 12
    )
    assert max(transient((2, t, i, k)) for _, t, i, k in states) == 4
    assert max(transient((1, t, i, k)) for _, t, i, k in states) <= 4
    assert max(transient((0, t + 2, i, k)) for _, t, i, k in states) == 2
    return {phase(s): step(s)[1] for s in states}
