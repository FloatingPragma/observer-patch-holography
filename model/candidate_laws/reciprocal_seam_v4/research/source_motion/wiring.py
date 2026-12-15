"""One reversible choice of electric records for every supported occupation word."""

from itertools import product

import networkx as nx

from ....reciprocal_seam.electric import ElectricField, swap_term
from . import physical


def tree(root, leaves, prefix, reverse=False):
    """Give each address its own binary fan with one gateway to its home."""
    def split(node, names, tag, path):
        child = (prefix, tag)
        edges = [*path, (node, child)]
        if len(names) == 1:
            yield names[0], edges
            return
        k = len(names)//2
        yield from split(child, names[:k], tag+"0", edges)
        yield from split(child, names[k:], tag+"1", edges)

    for name, edges in split(root, tuple(range(leaves)), "", []):
        if reverse:
            edges = [(b, a) for a, b in reversed(edges)]
        yield name, edges


def layout(size, parked):
    """A path joins any left port to any right port, including the parked partner."""
    n = 2*size
    start = [("A", i//2) for i in range(n)]
    stop = [("B", i//2) for i in range(n)]+[("B", size+i) for i in range(parked)]
    out = [dict(tree(u, len(stop), ("out", i))) for i, u in enumerate(start)]
    inc = [dict(tree(v, len(start), ("in", j), True)) for j, v in enumerate(stop)]
    paths = {}
    for i, j in product(range(len(start)), range(len(stop))):
        x, y = out[i][j], inc[j][i]
        chain = x+[(x[-1][1], y[0][0])]+y
        paths[i, j] = [(a, (a, b), b) for a, b in chain]
    return start, stop, paths


def masks(size, parked, *, net_only=None):
    """Fill the first feeder for any occupied contact. A double uses both."""
    n = 2*size
    slots = []
    for w in range(1 << n):
        used = []
        for i in range(0, n, 2):
            used.extend(range(i, i+((w >> i) & 3).bit_count()))
        slots.append(used)
    for net in range(parked+1):
        if net_only is not None and net != net_only:
            continue
        for w in physical.basis(size, net)[0]:
            a = slots[w & ((1 << n)-1)]
            b = slots[w >> n]+list(range(n, n+net))
            yield tuple(zip(a, b, strict=True))


def lengths(size, net, parked=2):
    """Track a coherent battery position per word in the exact occupation order."""
    paths = layout(size, parked)[2]
    return [2*sum(len(paths[key]) for key in pairs)
            for pairs in masks(size, parked, net_only=net)]


def section(link, loop):
    a, b, c = link
    if not loop:
        return ((a, b), (b, c)), (), (1, 2)
    left, right = ("start", b), ("end", b)
    return ((a, left), (left, b), (b, right), (right, c)), ((right, left),), (0, 3, 3, 0, 3)


def audit(size=4, parked=2, *, loop=False, funded=False):
    if loop and funded:
        raise ValueError("Select exactly one connector")
    start, stop, paths = layout(size, parked)
    ids = {e: k for k, e in enumerate(dict.fromkeys(e for p in paths.values() for e in p))}
    pieces = {e: section(e, loop) for e in ids}
    links = [edge for main, bypass, _ in pieces.values() for edge in main+bypass]
    nodes = {a: i for i, a in enumerate(dict.fromkeys(t for e in links for t in e))}
    edges = [(nodes[a], nodes[b]) for a, b in links]
    initial = dict(zip(edges, (x for _, _, prices in pieces.values() for x in prices), strict=True))
    if funded:
        initial = dict.fromkeys(edges, 0)
    chains = {e: [(nodes[a], nodes[b]) for a, b in v[0]] for e, v in pieces.items()}
    tails = [(v, ("tip", v)) for v in set(start+stop[:2*size])]
    degree = max(dict(nx.Graph(links+tails).degree()).values())
    if degree > 3:
        raise ValueError("Exceeded the gateway count")
    register = ElectricField(edges, initial=initial)
    original = register.divergence()
    if (loop or funded) and any(original.values()):
        raise ValueError("An exterior reading supplied charge")
    costs = []
    route = {}
    for (i, j), path in paths.items():
        current = start[i]
        expense = 0
        mask = 0
        for a, b, c in path:
            if a != current:
                raise ValueError("Interrupted connection")
            current = c
            for edge in chains[a, b, c]:
                x = register.read(*edge)
                register.apply_term(*edge, swap_term(0, 5, x))
                y = register.read(*edge)
                if y != x-3 or y != -register.read(*edge[::-1]):
                    raise ValueError("Reciprocal write failed")
                expense += y*y-x*x
            mask |= 1 << ids[a, b, c]
        if current != stop[j] or mask.bit_count() != len(path):
            raise ValueError("Invalid path")
        if expense != (18*len(path) if funded else 0):
            raise ValueError("Unpaid connection")
        change = {k: v-original[k] for k, v in register.divergence().items() if v != original[k]}
        if change != {nodes[start[i]]: -3, nodes[stop[j]]: 3}:
            raise ValueError("Unpaid junction")
        for a, b, c in reversed(path):
            for edge in reversed(chains[a, b, c]):
                register.apply_term(*edge, swap_term(5, 0, register.read(*edge)))
                if register.read(*edge) != initial[edge]:
                    raise ValueError("A route write survived")
        costs.append(expense)
        route[i, j] = mask
    records = 0
    peak = 0
    bills = {}
    for matching in masks(size, parked):
        booked = 0
        for pair in matching:
            if booked & route[pair]:
                raise ValueError("Overlapping electric currents")
            booked |= route[pair]
        records += 1
        length = booked.bit_count()*(4 if loop else 2)
        bills[length] = bills.get(length, 0)+1
        peak = max(peak, length)
    if funded:
        costs = battery(peak)
        if any(costs[0]-costs[n] != 9*n for n in bills):
            raise ValueError("One of the charged words cannot be supplied")
    return dict(words=records, paths=len(route), links=len(edges), peak=peak, degree=degree,
                peak_words=bills[peak], levels=len(bills), exterior=sum(bool(x) for x in original.values()),
                initial=sum(v*v for v in initial.values()), battery=costs if funded else [])


def battery(length):
    """Pay one newly written link by advancing a lower toward three held colours."""
    edges = [(j, j+1) for j in range(length+3)]
    start = [-3]*(length+1)+[-2, -1]
    field = ElectricField(edges, initial=dict(zip(edges, start, strict=True)))
    rows = []

    def measure(position):
        charges = {j: 0 for j in range(length+4)}
        charges[position] = -3
        charges.update({length+i: 1 for i in (1, 2, 3)})
        if field.divergence() != charges:
            raise ValueError("An exterior charge supplied work")
        if any(field.read(i, j) != -field.read(j, i) for i, j in edges):
            raise ValueError("Broken reciprocal copy")
        return int(sum(field.read(*k)**2 for k in edges))

    rows.append(measure(0))
    for j in range(length):
        field.apply_term(j, j+1, swap_term(5, 0, field.read(j, j+1)))
        rows.append(measure(j+1))
    for j in reversed(range(length)):
        field.apply_term(j, j+1, swap_term(0, 5, field.read(j, j+1)))
        if measure(j) != rows[j]:
            raise ValueError("The inverse failed to restore the supply")
    return rows


def curl():
    """Activate the triangle for one parent-law field step in both preparations."""
    edges = [(0, 1), (1, 2), (2, 3), (3, 4), (3, 1)]
    rows = []
    for fields in ((0, 3, 3, 0, 3), (-3, 0, 0, -3, 3)):
        e = ElectricField(edges, initial=dict(zip(edges, fields, strict=True)), faces=[(1, 2, 3)])
        before = e.divergence()
        e.step()
        record = [e.read(*edge) for edge in edges]
        if e.divergence() != before:
            raise ValueError("Charge changed under a source-free comparison")
        e.step(inverse=True)
        if tuple(e.read(*edge) for edge in edges) != fields:
            raise ValueError("The controller did not restore the triangle")
        rows.append(dict(fields=fields, readings=list(map(str, record)),
                         squares=str(sum(y*y for y in record))))
    return rows
