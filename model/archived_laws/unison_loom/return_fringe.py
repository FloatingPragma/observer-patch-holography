"""Tests of a second frequency on actual Loom return paths.

The journal supplies the routes and reset events. No upper sign is in it.
"""
import json
from collections import Counter
from math import cos, pi, sqrt

from flint import arb, ctx
import numpy as np

from ..chime import sphere
from .charge_choice import booking

KEY = "L2-9093"
# (home, most recent reset at that home). Zero denotes preparation.
MATCHES = (((227, 0), (172, 2)), ((29, 19), (267, 0)), ((80, 26), (70, 34)))
EXTRA = ((177, 3), (289, 5), (130, 10), (311, 12), (168, 27), (181, 35))
LOCAL = {KEY: ((271, 4), (163, 8), (209, 11)), "L2-7093": ((40, 0),)}
RHO = (3+sqrt(5))/2


def charge_path(info, home, start, resets=2):
    """Follow a vacancy or double by the contacts at its current address, including waits."""
    words = sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    if not 0 <= start < info["passes"] or not 0 <= home < len(words):
        raise ValueError("outside active history")

    def fires(h, t):
        codes = words[h, t]
        return bool(np.any(codes//27 != codes//3 % 3))

    if start and not fires(home, start-1):
        raise ValueError("start after a reset or at preparation")
    load = int(words[home, start, 0])//27
    if load not in (0, 2):
        raise ValueError("unmarked single")
    route, legs = [int(home)], []
    last = home
    for t in range(start, info["passes"]):
        slot = 0
        while slot < 3:
            code = int(words[last, t, slot])
            if code//27 != load:
                raise ValueError("broken path")
            other = info["partners"][last][slot]
            opposite = info["partners"][other].index(last)
            peer = int(words[other, t, opposite])
            y, u, v = code//9 % 3, code//3 % 3, code % 3
            if peer != 27*y+9*load+3*v+u or load+y != u+v or abs(u-v) > 1:
                raise ValueError("different contact words")
            if abs(load-y) == 2:
                raise ValueError("charge repaired")
            if u != load:
                last, slot = other, opposite
                route.append(int(last))
            slot += 1
        if fires(last, t):
            legs.append(dict(end=t+1, homes=route))
            if len(legs) == resets:
                if last != home:
                    raise ValueError("open path")
                return dict(home=home, charge=load-1, start=start, legs=legs, age=t+1-start,
                            flights=sum(len(leg["homes"])-1 for leg in legs))
            route = [int(last)]
    raise ValueError("stopped before the return")


def panel():
    info, _, _, receipts = booking(KEY)
    rows = [charge_path(info, *entry) for pair in MATCHES for entry in pair]
    for short, long in zip(rows[::2], rows[1::2], strict=True):
        if short["age"] != long["age"] or (short["flights"], long["flights"]) != (2, 6):
            raise ValueError("unmatched circuits")
    rows.extend(charge_path(info, *entry) for entry in EXTRA)
    reads = [(leg["end"], leg["homes"][-1]) for row in rows for leg in row["legs"]]
    if any(row["charge"] != -1 for row in rows):
        raise ValueError("need a vacancy")
    if len(set(reads)) != 2*len(rows):
        raise ValueError("overlapping exposures")
    return receipts[0]["active_sha256"], rows


def fringe(age, flights, winding, loss=1):
    """Ideal upper agreement on a closed trip at the proposed rate."""
    return cos(pi*RHO*(age*winding-loss*flights))**2


def paired(ratio=RHO, error=.01, flip=.001):
    """One read per complete path. The common phase may differ between pairs."""
    d = abs(4*ratio-round(4*ratio))
    gap = max(0., pi*d-error)
    pair = min(1., cos(gap/2)**4+2*flip)
    return dict(separation_turns=d, pair_upper=pair, fast_upper=pair**3,
                ordinary_lower=(1-flip-(error/2)**2)**6)


def split(rows, cells=4096):
    """Two reads per path. Cover a full turn of the common rate in turns.

    Evaluate the cosine only once at the closest distance over each cell.
    For equal counts a and m the same upper factor can be reused.
    """
    types = Counter((r["age"], r["flights"]) for r in rows)
    # D = distance of a*x - m*rho to the integers.  A cell has width
    # 1/cells, so D can fall by at most a/(2*cells) from its middle.
    with ctx.workprec(100):
        ratio = (3+arb(5).sqrt())/2
        circle = arb.pi()
        cache = {}
        values = []
        for j in range(cells):
            bound = arb(1)
            for (age, flights), n in types.items():
                index = (age*(2*j+1)) % (2*cells)
                key = (age, flights, index)
                if key not in cache:
                    w = arb(index)/(2*cells)-flights*ratio
                    m = (w+arb(1)/2).floor().unique_fmpz()
                    d = (abs(w-m)-arb(age)/(2*cells))*circle-arb(1)/100
                    cap = arb(1)
                    if d > 0:
                        v = (d/2).cos()**4+arb(2)/1000
                        if v < 1:
                            cap = v
                    cache[key] = cap**n
                bound *= cache[key]
            values.append(int((bound*10**10).upper().ceil().unique_fmpz()))
        return dict(cells=cells, worst_cell=int(np.argmax(values)),
                    fast_upper=max(values)/10**10,
                    ordinary_lower=(1-.001-.005**2)**(2*len(rows)))


def local_routes(key):
    """Check that the outbound and returning static contact phases cancel."""
    info, _, signs, receipts = booking(key)
    out = []
    for h, t in LOCAL[key]:
        path = charge_path(info, h, t, resets=3)
        edges = Counter()
        for leg in path["legs"]:
            homes = leg["homes"]
            edges.update(zip(homes, homes[1:]))
        if (path["flights"] != 4 or path["age"] != 3 or
                any(edges[y, x] != n for (x, y), n in edges.items())):
            raise ValueError("not a retraced four-contact return")
        actual = [int(signs[leg["end"]-1, leg["homes"][-1]]) for leg in path["legs"]]
        out.append(dict(path=path, ordinary_signs=actual))
    return dict(active=receipts[0]["active_sha256"], returns=out)


def relative(flights, ratio=RHO, loss=1, phase=0., visibility=1.):
    """Probability for an additional coherent comparison at the home."""
    if abs(visibility) > 1:
        raise ValueError("invalid visibility")
    return .5+.5*visibility*cos(2*pi*ratio*loss*flights+phase)


def contrast():
    """Bounds with a ratio tolerance and a total differential phase error."""
    separation = abs(4*RHO-round(4*RHO))
    angle = 2*pi*(separation-4*.005)-.01
    return dict(fast=relative(4), lower_only=relative(4, ratio=1),
                dephased=relative(4, visibility=0.), larger_loss=relative(4, loss=89),
                fast_upper=.501+.48*cos(angle), ordinary_lower=.499+.48*cos(.01))


def collect():
    digest, rows = panel()
    return dict(local={k:local_routes(k) for k in LOCAL}, contrast=contrast(),
                booking=KEY, active=digest, routes=rows,
                ideal_78=[fringe(r["age"], r["flights"], 78) for r in rows[:6]],
                one_per_return=paired(), two_per_return=split(rows))


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2, allow_nan=False))
