"""Reconstruct the U52 copies and price consecutive work bids."""
from math import isqrt
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if p.name == "level_indexed_repair")
sys.path.insert(0, str(ROOT))
try:
    from opening import prepare
finally:
    sys.path.pop(0)

T = run_path(str(HERE.parent / "third.py"))
SITES = (16, 7, 29, 33, 18, 35, 52)
EDGES = ((16, 33), (16, 7), (18, 7), (18, 35), (52, 35), (52, 33), (16, 29))
SIGN = (1, -1, 1, -1, 1, -1)
DIGEST = "756f53ada97dab998da9b7dcd55a3fa59abb141ab81671391c3b30067f0d8ff1"


def archive():
    return T["R"]["load"](HERE / "payments.json.gz", DIGEST)


def prices(counts):
    return tuple(counts[u][u]+counts[v][v]-counts[u][v]-counts[v][u] for u, v in EDGES)


def native(sample, row):
    buyers = {}
    for key, books in sample["books"].items():
        n, u = map(int, key.split("/"))
        bills = {}
        for s, word in books.items():
            blank = bytes.fromhex(row["words"][s])[sample["prefix"][s]:]
            bills[int(s)] = sum(op < 3 for op in bytes.fromhex(word)) - sum(op < 3 for op in blank)
        buyers.setdefault(n, {})[u] = bills
    return {n: prices(c) for n, c in buyers.items()}


def tally(near, base, site, cap):
    # Add one unit at a time after the blank clears. Each legal payment
    # moves this unit to the next door until retention or collection.
    sink = len(near)-1
    stock, hand = base["stock"].copy(), base["hand"].copy()
    sent = [0]*sink
    for _ in range(cap):
        u = site
        while u != sink and stock[u]:
            sent[u] += 1
            d = hand[u]
            hand[u] = (d+1) % 3
            u = near[u][d]
        if u != sink:
            stock[u] = 1
        yield {v: sent[v] for v in SITES}


def bids(a, base, cap):
    near = a.near.tolist()
    copies = [tally(near, base, u, cap) for u in SITES]
    for bills in zip(*copies, strict=True):
        yield prices(dict(zip(SITES, bills, strict=True)))


def lengths(lo, hi):
    """Outward bounds with common scale, including all root roundoff."""
    low = [isqrt(a*10**20) for a in lo]
    high = [isqrt(a*10**20)+1 for a in hi]
    upper = sum(high[i] if c > 0 else -low[i] for i, c in enumerate(SIGN))
    lower = sum(low[i] if c > 0 else -high[i] for i, c in enumerate(SIGN))
    return low, high, lower, upper


def green(a):
    """Approximate dipole solutions. Only the integer residuals certify them."""
    import numpy as np
    rhs = np.zeros((a.sink+1, len(EDGES)))
    for i, (u, v) in enumerate(EDGES):
        rhs[u, i], rhs[v, i] = 1, -1
    return solve(a, rhs)


def solve(a, rhs):
    import numpy as np
    live = np.flatnonzero(a.active)
    neighbors = a.near[live]
    h = np.zeros_like(rhs)
    r = rhs.copy()
    p = r.copy()
    rr = (r*r).sum(axis=0)
    for _ in range(700):
        lp = 3*p
        for col in neighbors.T:
            lp[live] -= p[col]
        alpha = rr / (p*lp).sum(axis=0)
        h += alpha*p
        r -= alpha*lp
        new = (r*r).sum(axis=0)
        if max(new) < 1.e-26:
            break
        p = r+p*(new/rr)
        rr = new
    scale = 10**14
    # Convert to Python integers before doing any bound calculations.
    return scale, [[int(round(x*scale)) for x in col] for col in h.T]


def grounded(a):
    near = a.near.tolist()
    active = {i for i, flag in enumerate(a.active) if flag}
    assert len(active) == 6426 and a.sink not in active
    depth = {a.sink: 0}
    frontier = {a.sink}
    while frontier:
        new = {u for u in active-depth.keys() if any(v in frontier for v in near[u])}
        depth.update({u: 1+min(depth[v] for v in near[u] if v in frontier) for u in new})
        frontier = new
    assert depth.keys() == active | {a.sink}
    for u in active:
        assert all(v == a.sink or (v in active and near[v].count(u) == 1) for v in near[u])
    return near, active, max(depth.values())


def tail(a):
    """Certify R to a thousandth and |W(n) - R| <= 46/n on this opening."""
    near, active, radius = grounded(a)
    scale, solutions = green(a)
    floors = []
    for (s, t), h in zip(EDGES, solutions, strict=True):
        assert s in active and t in active and h[a.sink] == 0
        residual = price = 0
        for u in active:
            adj = [h[v] for v in near[u]]
            residual += abs(3*h[u]-sum(adj)-scale*((u == s)-(u == t)))
            # Three times the stock term plus three times the worst
            # one- or two-door remainder at this sender.
            price += 3*abs(h[u])+max(abs(3*x-sum(adj)) for x in adj)
        err = radius*residual
        assert price+9*len(active)*err <= 3*scale*46
        span = h[s]-h[t]
        low = 1000*(span-2*err)//scale
        assert 1000*(span+2*err) < (low+1)*scale
        floors.append(low)
    assert floors == [666, 661, 689, 662, 666, 667, 665]
    # For every n >= 4096 extrapolate outwards by 12 thousandths.
    assert 46*1000 < 12*4096
    lo, hi = [x-12 for x in floors], [x+13 for x in floors]
    low, _, _, upper = lengths(lo, hi)
    assert 16*hi[0] < 19*lo[1]
    assert 24*upper < 2*low[1]
    return floors


def check():
    a = prepare(202, seed=1477)
    data, old = archive(), T["purchases"]()
    final = data["terminal"]
    assert len(final["stock"]) == len(final["hand"]) == a.sink+1
    assert all(final["stock"][v] in (0, 1) and final["hand"][v] in (0, 1, 2)
               for v in range(a.sink) if a.active[v])
    sample = native(data["sample"], old["3,3,0,0,0"]["1/1/0"])
    assert sample == {3: (7, 6, 7, 9, 6, 5, 7), 6: (14, 12, 12, 12, 12, 12, 11),
                      12: (24, 24, 24, 23, 25, 24, 24)}
    hits, exceptions, strict = [], [], []
    for n, b in enumerate(bids(a, data["terminal"], 4095), 1):
        if n in sample:
            assert b == sample[n]
        assert min(b) > 0 and 16*b[0] <= 19*b[1]
        if 16*b[0] == 19*b[1]:
            hits.append(n)
        low, high, lower, upper = lengths(b, b)
        # The U_j to U_(j+1) interval contains both two-way trips.
        if 18432*upper >= 2*1535*max(low[0:2]):
            assert 18432*lower > 2*1535*max(high[0:2])
            exceptions.append(n)
        if n == 4:
            assert b[:6] == (7, 6, 11, 9, 9, 7)
            # If only 7 - tau is left at 18 for both flights, even four fails.
            assert (7*1536-1)*upper < 2*1535*low[2]
        if 18432*upper >= 2*1535*low[1]:
            strict.append(n)
        # For d(16,7)=2 and nonnegative local delays, gain*S < 0.71.
        assert 200*upper < 71*low[1]
    assert hits == [9] and exceptions == [4] and strict == [4, 9]
    return hits, exceptions, strict, tail(a)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
