"""Find the allowed four-booking circuits and compare ordered physical writes."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations

import networkx as nx
import numpy as np

from ...joined import sector
from ..survey import dynamics, screen_patch


def find(data):
    near = defaultdict(set)
    for i, j in data.edges[data.count == 2]:
        near[int(i)].add(int(j))
        near[int(j)].add(int(i))
    rows = []
    for i in sorted(near):
        for j in sorted(near[i]):
            if i >= j:
                continue
            for k in sorted(near[j]):
                if i >= k:
                    continue
                for l in sorted(near[k] & near[i]):
                    if l > j and len(set(data.terminals[[i, j, k, l]].ravel())) == 8:
                        rows.append((i, j, k, l))
    if not rows:
        raise ValueError("No four distinct disjoint bookings")
    return np.array(rows)


def orders(rows):
    """First continuation by survey index, for either drawing order."""
    choices = {}
    for row in rows.tolist():
        for r in (row, row[::-1]):
            for k in range(len(r)):
                i, j, *tail = r[k:]+r[:k]
                choices[i, j] = min(tail, choices.get((i, j), tail))
    return np.array([(i, j, *pair) for (i, j), pair in sorted(choices.items())])


def patch(data):
    names, links, _ = screen_patch.read()
    net = nx.Graph()
    net.add_edges_from((i, int(j)) for i, row in enumerate(links) for j in row if j > i)
    root = int(np.searchsorted(names, data.homes[0]))
    live = net.subgraph(nx.node_connected_component(net, root)).copy()
    slots = np.searchsorted(names, data.labels)[data.terminals]
    if set(slots.ravel())-set(live):
        raise ValueError("An assignment leaves the active component")
    return live, slots


def relay(net, i, j):
    h, = set(net[i]) & set(net[j])
    return h


def trace(net, ends, pair):
    """Act on the actual lower and vacant registers, leaving the other arm neutral.

    The one-charge loop goes 03210. The two-charge loop goes 03,32,10,21.
    The latter is one crossing history followed by the inverse direct history.
    """
    moves = [(0, 3), (3, 2)]+([(1, 0), (2, 1)] if pair else [(2, 1), (1, 0)])
    occupied = set(ends[:2] if pair else ends[:1])
    start = occupied.copy()
    writes = Counter()
    x = z = power = 0
    route = []
    for a, b in moves:
        i, j = ends[a], ends[b]
        h = relay(net, i, j)
        for u, v in ((i, h), (h, j)):
            if u not in occupied or v in occupied:
                raise ValueError("Service outside the vacancy domain")
            occupied.remove(u)
            occupied.add(v)
            edge = min(u, v), max(u, v)
            sign = 1 if u < v else -1
            read = dynamics.swap_term(5, 0, sign*writes[edge])
            if (read.left, read.right) != (0, 5):
                raise ValueError("No transfer")
            writes[edge] = sign*read.flux
            route.append((u, v))
    if start != occupied:
        raise ValueError("Open circuit")
    # Multiply the endpoint Paulis in time order as i^power X^x Z^z.
    address = {u: k for k, u in enumerate(sorted({i for step in route for i in step}))}
    for u, v in route:
        power -= 1 if u < v else -1
        for home, other in ((u, v), (v, u)):
            slot = sorted(net[home]).index(other)
            bit = 1 << address[home]
            if slot != 0:
                power += 2*bool(x & bit)
                z ^= bit
            if slot != 2:
                x ^= bit
            power += slot == 1
    return (x, z, power % 4), writes


def verify(net, slots, rows):
    """Check all simultaneous routes, including the two neutral relays."""
    @lru_cache(maxsize=None)
    def check(ends):
        single, first = trace(net, ends, False)
        double, second = trace(net, ends, True)
        if first != second or single[:2] != double[:2] or (single[2]-double[2]) % 4 != 2:
            raise ValueError("The two records do not differ by just a minus")
        if any(v % 3 for v in first.values()):
            raise ValueError("Nonintegral circulation")
        return sum((v//3)**2 for v in first.values())

    closed = Counter()
    for marks in slots[rows].tolist():
        rails = list(zip(*marks))
        for pairs in (((0, 3), (1, 2)), ((0, 1), (3, 2))):
            middle = {relay(net, r[i], r[j]) for r in rails for i, j in pairs}
            if len(middle) != 4 or middle.intersection(sum(marks, [])):
                raise ValueError("Simultaneous pulses share a route")
        closed.update(check(r) for r in rails)
    return dict(winding=dict(sorted(closed.items())), loops=check.cache_info().currsize)


def triangles(data, net, slots):
    """Find three disjoint bookings on a common pair of junctions."""
    groups = defaultdict(set)
    for i, j in data.edges[data.count == 2]:
        hubs = tuple(relay(net, a, b) for a, b in zip(slots[i], slots[j]))
        if hubs[0] == hubs[1]:
            raise ValueError("Coincident triangle relays")
        groups[hubs].update((int(i), int(j)))
    rows = []
    for hubs, group in groups.items():
        for row in combinations(sorted(group), 3):
            marks = set(slots[list(row)].ravel())
            if len(marks) != 6:
                continue
            if not all(set(net[h]) == set(slots[list(row), k]) for k, h in enumerate(hubs)):
                raise ValueError("An occupied arm is outside its junction")
            rows.append(row)
    return np.array(sorted(rows))


def survey(data):
    rows = find(data)
    net, slots = patch(data)
    count = net.number_of_edges()-len(net)+1
    code = sector.prepare(net, (1 << count)-1)
    result = verify(net, slots, rows)
    first = orders(rows)
    tri = triangles(data, net, slots)
    return first, orders(tri), dict(**result, triangles=len(tri), holders=len(net),
                       cycles=code["cycles"], free=code["free"],
                       circuits=len(rows), starts=len(first), sites=len(np.unique(first[:, 0])),
                       example=data.reports[first[0]].tolist())
