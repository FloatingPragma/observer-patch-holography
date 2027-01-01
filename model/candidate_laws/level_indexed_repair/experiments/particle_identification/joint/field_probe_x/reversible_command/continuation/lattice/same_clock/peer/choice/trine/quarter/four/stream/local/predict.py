"""Use only the early book at 0 and the declared service and funding options."""

from collections import Counter, deque
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ID = run_path(str(HERE / "identify.py"))
PARENTS = run_path(str(HERE.parent / "read.py"))["PARENTS"]
H = ID["H"]
N = ID["MOD"]
OFFERS = {"A": (3, 3, 8), "B": (1, 2, 17), "C": (3, 3, 6)}
DEPOSIT = 80000
TRIGGER = 520
JOBS = (16, 64, 256, 1026)
START = 513
LAG = 23086
END = START + 127 + LAG
assert 3 * END < DEPOSIT


def chart(row):
    ids = row["ids"] + [row["sink"]]
    near = tuple(tuple(ids.index(u) for u in vs) for vs in row["near"])
    priority = tuple(ids.index(u) for u in row["order"][0])
    assert ids[0] == 0 and ids[21] == 7
    return near, priority


def drain(near, initial, funds):
    """Issue every available surplus at a time. The final turns commute."""
    hands = list(initial)
    q = deque(funds)
    stock = [funds.get(u, 0) for u in range(22)]
    total = 0
    while q:
        u = q.popleft()
        n, stock[u] = stock[u], 0
        if u == 0:
            total += n
        a = hands[u]
        m, r = divmod(n, 3)
        hands[u] = (a + r) % 3
        for k, v in enumerate(near[u]):
            value = m + int((k - a) % 3 < r)
            if value and v < 22:
                if not stock[v]:
                    q.append(v)
                stock[v] += value
    return total, tuple(hands)


def costs(near, initial, offer):
    issued, hands = drain(near, initial, {21: DEPOSIT, **Counter(offer)})
    prices = []
    for job in JOBS:
        lo, hi = 0, job
        while hi - lo > 1:
            i = (lo + hi) // 2
            if drain(near, hands, {0: i})[0] >= job:
                hi = i
            else:
                lo = i
        prices.append(hi)
    return issued, tuple(prices)


def possibilities(info):
    for a, b in product(*info["hands"]):
        yield (info["first"], *a, *b)


def calculate(row):
    info = ID["identify"](row, through=512)
    print(
        "Learned",
        info["group"],
        info["identified_entry"],
        info["offset"],
        info["previous"],
        info["previous_counts"],
        list(map(len, info["hands"])),
    )
    return info


def simulate(near, priority, initial, until, begin=0, offer=None):
    """Assume only that 7 pays 0 once each visit. Return 0's view."""
    order = {v: 3 + i for i, v in enumerate(priority)}
    lanes = [set(), set()]
    for i in range(21):
        u = i
        n = 0
        while u:
            n += 1
            u = PARENTS[u - 1]
        lanes[n % 2].add(i)
    if not begin:
        hand = list(initial)
        stock = [0] * 23
        credits = [0] * 21
    else:
        a, b, c = initial
        hand, stock, credits = list(a), list(b), list(c)
    record = bytearray()
    for n in range(begin, until):
        for lane in (1, 0):
            pending = []
            if lane:
                pending.append(order[21])
            for i in lanes[lane]:
                count = min(stock[i], 3)
                if not count:
                    continue
                stock[i] -= count
                for _ in range(count):
                    d = hand[i]
                    hand[i] = (d + 1) % 3
                    v = near[i][d]
                    if not i:
                        record.append(d)
                    if v == 0:
                        pending.append(order[i])
                    elif v < 21:
                        if credits[v] < TRIGGER:
                            credits[v] += 1
                        stock[v] += 1
            if lane:
                record.extend(sorted(pending))
                stock[0] += len(pending)
                credits[0] += len(pending)
            if offer:
                for v in offer:
                    if credits[v] == TRIGGER:
                        stock[v] += offer[v]
                        credits[v] = TRIGGER + 1
    if offer:
        # The cost calculation may move all funding to the opening only
        # after verifying that each surviving trajectory gets every grant.
        assert all(credits[v] == TRIGGER + 1 for v in offer)
    # The feeder and the boundary have no stored registers here.
    return bytes(record), (tuple(hand), tuple(stock), tuple(credits))


def forward(near, priority, info):
    states = {simulate(near, priority, h, 512) for h in possibilities(info)}
    print("Distinct early states", len(states))
    assert len({w for w, s in states}) == 1
    assert all(
        s[2][v] < TRIGGER for w, s in states for grant in OFFERS.values() for v in grant
    )
    return states


def forecast(row, feeder):
    info = calculate(row)
    near, priority = chart(row)
    states = forward(near, priority, info)
    options = {}
    prices = {}
    for k, o in OFFERS.items():
        # Older credits at untriggered stations cannot affect any later issue.
        reduced = {
            (w, (a, b, tuple(t if v in o else 0 for v, t in enumerate(c))))
            for w, (a, b, c) in states
        }
        options[k] = {
            w + simulate(near, priority, s, END, 512, Counter(o))[0] for w, s in reduced
        }
        prices[k] = {costs(near, (*h, feeder), o) for h in possibilities(info)}
        print(k, len(reduced), len(options[k]), prices[k], flush=True)
    return info, options, prices


def distinguish(a, b):
    common = min(map(len, a | b))

    def disjoint(n):
        return {s[:n] for s in a}.isdisjoint({s[:n] for s in b})

    if not disjoint(common):
        return None
    lo, hi = 0, common
    while hi - lo > 1:
        i = (lo + hi) // 2
        if disjoint(i):
            hi = i
        else:
            lo = i
    return hi
