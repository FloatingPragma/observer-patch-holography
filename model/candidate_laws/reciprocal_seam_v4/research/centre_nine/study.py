"""Two strict openings, exact camera score ceilings and a funded escape route."""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise, product
import json

import networkx as nx

from ..centre.rule import Contact, Q, Y, full, price, share, strict
from ..cut_colour.study import camera, sources
from ..work.rule import exchange

# Indices on the ten sites in the pinned camera receipt. 9 is the held weak.
POSITIONS = tuple(product(range(3), range(3, 6), range(6, 9)))
FIVE = (34, 31, 31, 30, 25, 25, 24, 20, 20, 30, 25, 25, 26, 19, 19, 16, 24, 20, 20, 16)


def floors(owners, sites, exterior=False):
    """Exact weak minima on the enrolled graph, lower bounds on any completion."""
    g = camera.inventory(owners)
    if exterior:
        g = nx.Graph(
            (i, j) for i, o in owners.items() for j in o.peers if j is not None
        )
        fringe = [i for i in g if None in owners[i].peers]
        # Any unlisted shortcut must pay at least one hop between open ports.
        g.add_edges_from(product(fringe, repeat=2))
    d = [nx.single_source_shortest_path_length(g, i) for i in sites]

    def cost(a, b, c):
        return d[9][sites[a]] + d[b][sites[c]]

    return {
        p: min(cost(a, b, c), cost(b, c, a), cost(c, a, b))
        for p in POSITIONS
        for a, b, c in [p]
    }


def bounds(lengths, budget):
    ok = [w for w in POSITIONS if lengths[w] <= budget]
    adj = [
        [i for i, w in enumerate(ok) if sum(a != b for a, b in zip(v, w)) == 1]
        for v in ok
    ]

    def apply(x):
        return [sum(x[i] for i in row) for row in adj]

    x = [1] * len(ok)
    if budget == 5:
        x = list(FIVE)
        assert len(x) == len(ok) and apply(x) == [5 * t for t in x]
    elif budget == 4:
        for _ in range(5):
            x = [a + b for a, b in zip(x, apply(x), strict=True)]
    return (
        len(ok),
        2 + max(F(a, b) for a, b in zip(apply(x), x, strict=True)),
        2 + F(sum(map(len, adj)), len(ok)),
    )


def tree(cuts, q):
    initial = {e: sum(2 * q[j] for j in nodes) % 6 for e, nodes in cuts.items()}
    arms = []
    for left, right in ((0, 9), (6, 3)):
        edge = tuple(sorted((left, right)))
        assert left in cuts[edge] and right not in cuts[edge]
        f = sum(q[j] for j in cuts[edge])
        c = Contact(6, 0, f, 9 - f**2, initial[edge], 0)
        arms.append(strict(c))
        assert sum(a**2 for *_, a in arms[-1]) == 1
        for x, _, _, _ in arms[-1]:
            assert x.check() == c.check() and x.credit == 1 and x.z % 2 == 1
    assert all(z % 2 == 0 for z in initial.values())
    budget = sum(price(z) for z in initial.values()) + 4

    def field(p):
        return {e: sum(3 if j in p else 2 for j in u) % 6 for e, u in cuts.items()}

    costs = Counter(sum(price(z) for z in field(p).values()) for p in POSITIONS)
    breaks = Counter(
        tuple(sorted(e for e, z in field(p).items() if z == 0)) for p in POSITIONS
    )
    return arms, budget, costs, breaks


def enrolled_route(owners, sites):
    g = camera.inventory(owners)
    exterior = g.copy()
    fixed = set(sites) - {sites[6], sites[3]}
    exterior.remove_nodes_from(fixed | {sites[6]})
    p = [sites[6], sites[3]]
    hops = nx.single_source_shortest_path_length(exterior, 48011627)
    while hops[p[-1]]:
        p.append(min(y for y in exterior[p[-1]] if hops[y] == hops[p[-1]] - 1))
    assert len(p) == len(set(p)) == 51
    for a, b in pairwise(p):
        for i, j in ((a, b), (b, a)):
            o = owners[i]
            assert o.services[o.peers.index(j)] >> 4 != 3
    d = nx.multi_source_dijkstra_path_length(g, fixed)
    return p, [d[i] for i in p[-2:]]


def run_pair(arm, steps=49, cap=9, relay=True):
    """Two visits implement one involution. Seat 0 is site 6, seat 1 is site 3."""
    x, side, _, _ = arm
    assert x.z == 1 and x.credit == 1
    labels = [x.left, x.right] + [0] * steps
    credit = [1 - side, side] + [0] * steps
    flux = [x.f] + [0] * steps
    total = [9] + [cap] * steps
    z = [x.z] + [0] * steps

    def visit(j):
        a, b = labels[j : j + 2]
        u, v = credit[j : j + 2]
        if a and b:
            if relay:
                credit[j : j + 2] = share(a, b, u, v)
            return
        c = Contact(a, b, flux[j], total[j] - flux[j] ** 2, z[j], u + v)
        y = full(c)
        assert y.check() == c.check() and full(y) == c
        labels[j : j + 2] = y.left, y.right
        credit[j : j + 2] = (y.credit, 0) if y.left else (0, y.credit)
        z[j], flux[j] = y.z, y.f

    for i in range(steps):
        for j in (i + 1, i, i + 1):
            visit(j)
            assert sum(t % 2 for t in z) + sum(credit) == 2
            assert z[0] % 3 == 1 and all(t % 3 == 0 for t in z[1:])
    cols = [i for i, t in enumerate(labels) if t]
    a, b = cols
    assert [labels[a], labels[b]] == [x.left, x.right] and b - a in (1, 2)
    assert sum(credit) == 2 - (b - a) and all(t % 2 for t in z[a:b])
    return (a, b), tuple(credit), tuple(flux), tuple(z)


def read(arms, **kwargs):
    arrival = Counter()
    odd = F(0)
    for arm in arms:
        c, side, flag, amp = arm
        pos, credit, flux, z = run_pair(arm, **kwargs)
        arrival[pos] += amp**2
        if kwargs.get("cap", 9) < 9:
            odd = None
            continue
        a, b = pos
        assert b == a + 1
        # Terminal booked label exchange at the occupied pair. It moves
        # the electric reading and reserve, leaving the credit in place.
        (partner,) = (
            u for u in arms if u[1:3] == (side, flag) and u[0].left == c.right
        )
        other = list(flux)
        paid = exchange(c.left, c.right, flux[a], 9 - flux[a] ** 2)
        assert paid.admitted and paid.reserve + paid.term.flux**2 == 9
        other[a] = paid.term.flux
        assert other[a] == flux[a] + Q[c.right] - Q[c.left]
        assert Y[c.left] == Y[c.right]
        assert run_pair(partner, **kwargs) == (pos, credit, tuple(other), z)
        odd += (amp**2 - amp * partner[-1]) / 2
    assert sum(arrival.values()) == 1
    return dict(arrival), odd


def run():
    layouts = list(sources())
    record = json.loads((camera.HERE / "record.json").read_bytes())
    owners = camera.camera.load_camera()
    print(record["manifest_sha256"])
    for i, (cuts, q) in enumerate(layouts):
        layout = record["layouts"][i]
        sites = layout["sites"] + [layout["probe"]]
        arms, budget, costs, breaks = tree(cuts, q)
        print(i + 1, "budget", budget, "costs", costs, "zero cuts", breaks)
        f = floors(owners, sites)
        print("enrolled", Counter(f.values()))
        for b in range(4, 7):
            print(b, bounds(f, b))
        print("any completion", bounds(floors(owners, sites, True), 4))
        if i == 0:
            print("route, final distances", enrolled_route(owners, sites))
            for opt in ({}, {"cap": 8}, {"relay": False}):
                print(opt, read(arms[1], **opt))


if __name__ == "__main__":
    run()
