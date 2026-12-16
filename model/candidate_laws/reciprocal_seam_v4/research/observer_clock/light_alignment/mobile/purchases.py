"""Local debits for a held charge, including both long routes to its partner."""

from dataclasses import dataclass
from math import sin, exp

import networkx as nx
import numpy as np
from scipy.sparse.linalg import splu

from ..joint_price import bath, supplier
from ..pair_source import loops, pulse


# Work unit 1/108. A temporary positive controller step covers either direction.
SCALE = 2**23
TRIALS = 192
BONUS = 12
FINE = 2**26
WEIGHT = exp(-1/(12*sin(1/20)))


@dataclass
class Panel:
    graph: nx.Graph
    parks: tuple
    # All endpoints are integers in units 1/(108 FINE).
    link: dict
    held: dict
    depths: dict
    verified: dict


def survey():
    chart, d, curl = loops.geometry()
    pulse.certificate(chart, pulse.faces(chart)[0])
    graph = nx.Graph()
    graph.add_edges_from(chart.seams)
    parks = tuple(sorted(x for x in graph if graph.degree(x) == 1)[:2])
    if not (bath.J == 3 and bath.CHI == 1/108 and supplier.BIN == bath.CHI/FINE
            and len(parks) == 2):
        raise ValueError("Check work units or parking sites")
    return chart, d, curl, graph, parks


def square(columns):
    # Every square and every sum fits in a signed word on this survey.
    if (len(columns)*(2*SCALE)**2 >= 2**62 or np.max(abs(columns)) > 2*SCALE
            or columns.dtype != np.int64):
        raise ValueError("Unsafe witness size")
    return np.einsum("ij,ij->j", columns, columns)


def witnesses(chart, d, curl, routes, batch=128):
    """Reuse the two sparse factorizations, verify each column in integers."""
    solvers = [splu((m.T @ m).astype(float).tocsc()) for m in (d, curl)]

    def fit(matrix, solve, target):
        rhs = matrix.T @ target
        real = solve.solve(rhs.astype(float))
        if not np.all(abs(real) < 10**4):
            raise ValueError("Unresolved field witness")
        return matrix @ np.rint(SCALE*real).astype(np.int64)

    if max(d.getnnz(axis=1).max(), curl.getnnz(axis=1).max()) > 2:
        raise ValueError("Wrong boundary size")
    for start in range(0, len(routes), batch):
        chunk = routes[start:start+batch]
        raw = np.zeros((len(chart.seams), len(chunk)), dtype=np.int64, order="F")
        for j, path in enumerate(chunk):
            for x, y in zip(path, path[1:]):
                raw[chart.index[min(x, y), max(x, y)], j] = 1 if x < y else -1
        grad = fit(d, solvers[0], raw)
        feasible = SCALE*raw-fit(curl, solvers[1], raw)
        if (d.T @ (feasible-SCALE*raw)).any():
            raise ValueError("The launch changed charge")
        high = square(feasible)
        low = high-square(feasible-grad)
        for a, b in zip(low, high, strict=True):
            # One full charge costs 9/108 per unit field square.
            yield 9*int(a), 9*int(b)


def debit(interval):
    """Certify one register record before decoding it without the field witnesses."""
    low, high = interval
    if not (-10*SCALE**2 < low <= high < 10*SCALE**2):
        raise ValueError("The extra positive controller step is insufficient")
    # Include the bonus on entry to the output, return it on a separate step.
    low += BONUS*SCALE**2
    high += BONUS*SCALE**2
    step = (high+SCALE**2-1)//SCALE**2
    if (step*SCALE**2-low)*FINE+SCALE**2 >= 5*SCALE**2*FINE:
        raise ValueError("An excited line can enter the selected setting")
    # Calibrate the fine input offset away from an output-bin boundary.
    # The uncertainty of the prepared offset is 1/64 of a fine bin.
    for offset in (16, 48):
        first = ((step*SCALE**2-high)*FINE*64+(offset-1)*SCALE**2)//(64*SCALE**2)
        last = ((step*SCALE**2-low)*FINE*64+(offset+1)*SCALE**2)//(64*SCALE**2)
        if first == last:
            return decode(step, first)
    raise ValueError("Both input settings straddle output bins")


def decode(step, final):
    """Use only the two displayed bins, including the controller refund."""
    if step <= 0 or final < 0:
        raise ValueError("Invalid work record")
    centre = (step-BONUS)*FINE-final
    return centre-1, centre+1


def acquire():
    chart, d, curl, graph, parks = survey()
    live = graph.copy()
    live.remove_nodes_from(parks)
    if not nx.is_connected(live) or max(dict(live.degree).values()) > 3:
        raise ValueError("Need one connected mobile component and at most three ports")
    edges = sorted(tuple(sorted(e)) for e in live.edges)
    paths = {}
    for park in parks:
        paths[park] = {park: (park,)}
        for x, y in nx.bfs_edges(graph, park, sort_neighbors=sorted):
            paths[park][y] = paths[park][x]+(y,)
    sites = sorted(live)
    launches = edges+[paths[p][x] for p in parks for x in sites]
    data = iter(witnesses(chart, d, curl, launches))
    link = {e: debit(next(data)) for e in edges}
    held, depths, verified = {}, {}, {}
    for park in parks:
        prices = {x: next(data) for x in sites}
        verified[park] = prices
        prices[park] = (0, 0)
        record = {park: (0, 0)}
        for x, path in paths[park].items():
            if x not in live:
                continue
            parent = path[-2]
            lower, upper = record[parent]
            a, b = prices[x]
            c, f = prices[parent]
            lo, hi = debit((a-f, b-c))
            record[x] = lower+lo, upper+hi
        del record[park]
        held[park] = record
        depths[park] = max(len(p)-1 for p in paths[park].values())
    return Panel(live, parks, link, held, depths, verified)
