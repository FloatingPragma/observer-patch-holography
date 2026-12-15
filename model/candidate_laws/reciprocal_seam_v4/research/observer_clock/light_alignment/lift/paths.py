"""Recover the two circuits meeting a contact using only signed drops and ports."""

from collections import Counter
from dataclasses import dataclass

from ..bearings import solid, survey
from ..joint_price import bath


@dataclass(frozen=True)
class Book:
    vectors: dict
    routes: tuple
    tips: tuple
    # Link identifiers in the response matrix, for independent pulse checks.
    links: dict


def circuits(graph, active, addresses, contact):
    """Orient the first circuit through root to tip and the second oppositely."""
    column = graph.edges.getrow(active)
    if column.nnz != 2 or set(column.data) != {-1, 1}:
        raise ValueError("The charged contact needs two opposite readings")
    out = []
    for face in sorted(column.indices):
        segment = graph.edges.getcol(face).tocoo()
        forward = 1 if contact[0] < contact[1] else -1
        direction = forward*int(graph.edges[active, face])*(1-2*len(out))
        hops = {}
        for edge, sign in zip(segment.row, segment.data, strict=True):
            i, j = addresses[edge][::int(sign*direction)]
            if i in hops:
                raise ValueError("Branch in a proposed circuit")
            hops[i] = j
        if set(hops) != set(hops.values()):
            raise ValueError("Open circuit")
        out.append(hops)
    if out[0][contact[0]] != contact[1] or out[1][contact[1]] != contact[0]:
        raise ValueError("Shared link did not have the agreed order")
    return tuple(out)


def loop(hops, start, other):
    if set(hops).intersection(other):
        raise ValueError("The other contact could be occupied")
    result = []
    at = start
    for _ in hops:
        end = hops[at]
        result.append((at, end))
        if (end == start) != (len(result) == len(hops)):
            raise ValueError("An enclosing circuit must be simple")
        at = end
    return tuple(result)


def track(a, b):
    """First a, then b, then their respective inverses. Count real signed writes."""
    record = a+b+tuple((j, i) for i, j in reversed(a))+tuple((j, i) for i, j in reversed(b))
    at = record[0][0]
    net = Counter()
    peak = 0
    for start, end in record:
        if at != start:
            raise ValueError("Disconnected itinerary")
        net[min(start, end), max(start, end)] += 1 if start < end else -1
        peak = max(peak, sum(x*x for x in net.values()))
        at = end
    if any(net.values()) or at != record[0][0]:
        raise ValueError("Open electric or position account")
    return record, peak


def prepare():
    reports, fixture = survey.acquire()
    graph = survey.reconstruct(reports)
    solid.bands(graph)
    points = solid.coordinates(graph, *solid.solve(graph))
    addresses = [[] for _ in range(graph.edges.shape[0])]
    for x, ports in graph.ports.items():
        for i in ports:
            addresses[i].append(x)
    if any(len(row) != 2 for row in addresses):
        raise ValueError("Each port needs a reciprocal record")
    addresses = [tuple(sorted(row)) for row in addresses]
    links = {pair: i for i, pair in enumerate(addresses)}
    vectors, routes = {}, []
    for side, contact in enumerate(bath.LINKS):
        active = links[tuple(sorted(contact))]
        maps = circuits(graph, active, addresses, contact)
        routes.append(tuple(tuple(loop(m, x, bath.LINKS[1-side]) for m in maps)
                            for x in contact))
        for hops in maps:
            for i, j in hops.items():
                lo, hi = sorted((i, j))
                edge = graph.edges.getrow(links[lo, hi])
                if edge.nnz != 2 or set(edge.data) != {-1, 1}:
                    raise ValueError("Need a resolved direction at every step")
                positive, = edge.indices[edge.data == 1]
                negative, = edge.indices[edge.data == -1]
                diff = tuple(int(u-v) for u, v in zip(points[positive], points[negative], strict=True))
                if sum(x*x for x in diff)*500**2 < solid.SCALE**2:
                    raise ValueError("Direction too small for the stated angular bound")
                vectors[lo, hi] = diff
                vectors[hi, lo] = tuple(-x for x in diff)
    return Book(vectors, tuple(routes), bath.LINKS, links), fixture
