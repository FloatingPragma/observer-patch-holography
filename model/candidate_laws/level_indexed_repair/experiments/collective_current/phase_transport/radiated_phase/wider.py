"""Extend the four stripes on the same physical graph, retaining every collector."""

from dataclasses import replace
from functools import cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE / "layout.py"))
LAB = RIG["LAB"]
WINDOW = run_path(str(LAB["legacy"] / "mirror_run.py"))["window"]


@cache
def opening(radius, reverse):
    a = WINDOW(radius + (7 if reverse else 3))
    ix = {h: k for k, h in enumerate(a.names)}
    central, _, _ = LAB["chart"](202, 0)
    dist = LAB["discs"]["region"]["region"](central.home, radius)
    xy, bearing = {central.home: (0, 0)}, {central.home: 0}
    near, steps = LAB["discs"]["near"], LAB["STEPS"]
    stock, hand = a.stock.copy(), a.hand.copy()
    coords = {}
    for h, d in sorted(dist.items(), key=lambda row: row[1]):
        x, b = xy[h]
        parity = d % 2
        if d < radius:
            for k, v in enumerate(near(h)):
                side = (k + bearing[h]) % 3
                p = LAB["add"]((x, b), steps[side], 1 - 2 * parity)
                assert xy.setdefault(v, p) == p
                heading = (side - near(v).index(h)) % 3
                assert bearing.setdefault(v, heading) == heading
        u = 2 * ix[h] + parity
        assert bool(a.active[u]) == (h % 257 != 139)
        if not a.active[u]:
            continue
        for door, v in enumerate(near(h)):
            target = a.sink if v % 257 == 139 else 2 * ix[v] + 1 - parity
            assert a.near[u, door] == target
        coords[x, b] = u
        first, n = RIG["TABLE"][parity][b % 4]
        hand[u] = (first - bearing[h]) % 3
        if not parity:
            stock[u] += n
    assert len(set(xy.values())) == len(dist)
    return replace(a, stock=stock, hand=hand), coords


def prepare(radius, reverse):
    from engine import Settlement
    a, coords = opening(radius, reverse)
    return Settlement(a), coords, radius
