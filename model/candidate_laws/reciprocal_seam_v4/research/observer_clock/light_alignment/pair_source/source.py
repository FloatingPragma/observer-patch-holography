"""Reversible empty-to-dual source on a joined Level 4 booking."""

from hashlib import sha256
from itertools import pairwise
import json
from math import cos, pi, sin, sqrt

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from .....dynamics import PHASE_DENOMINATOR as UNIT, RATE
from ..transfer import waves

LEFT = waves.PATH
RIGHT = (1197, 1189, 1210, 1211, 1208, 1188)
JOIN = (LEFT[0], 1205, 1194, RIGHT[0])
ARM = (LEFT, RIGHT)
CHARGES = CHARGE_THIRDS[1:6]
FIELDS = (-1, 0, -2, 1, None)
RUNG = 64


def connector(f):
    return (0, 0, 0) if f is None else (0, f+3, -f)


def blank(f):
    links = dict(zip(pairwise(JOIN), connector(f), strict=True))
    for sign, path in zip((1, -1), ARM, strict=True):
        for j, edge in enumerate(pairwise(path)):
            links[edge] = 0 if f is None else sign*(f if j % 2 == 0 else -3-f)
    return links


def divergence(fields):
    net = {}
    for (a, b), value in fields.items():
        net[a] = net.get(a, 0)+value
        net[b] = net.get(b, 0)-value
    return {i: q for i, q in net.items() if q}


def exterior(wiring, inside):
    """Complete each component after removing the two guides and the connector."""
    graph = nx.Graph()
    graph.add_edges_from(sorted(wiring))
    graph.remove_edges_from(inside)
    demand = {i: -q for i, q in divergence(inside).items()}
    outside = {}
    for component in nx.connected_components(graph):
        tree = nx.bfs_edges(graph, min(component), sort_neighbors=sorted)
        for parent, child in reversed(list(tree)):
            carry = demand.get(child, 0)
            if carry:
                outside[child, parent] = carry
                demand[parent] = demand.get(parent, 0)+carry
        if demand.get(min(component), 0):
            raise ValueError("Unbalanced electrical component")
    for a, b in inside | outside:
        if not (wiring[a, b] == wiring[b, a] > 0):
            raise ValueError("No reciprocal port")
    return outside


def booking(wiring, f):
    for path in ARM:
        ranks = [wiring[edge] for edge in pairwise(path)]
        if not all((a < b) == (j % 2 == 0) for j, (a, b) in enumerate(pairwise(ranks))):
            raise ValueError("Wrong alternation")
    inside = blank(f)
    outside = exterior(wiring, inside)
    if divergence(inside | outside):
        raise ValueError("Charged blank")
    rows = sorted([a, b, q] for (a, b), q in outside.items())
    digest = sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()
    return dict(field=f, exterior_sha256=digest, edges=len(rows),
                payments=[payments(f, q) for q in CHARGES])


def positions(f, q, i, j):
    """The occupied word includes the varying link readings on both arms."""
    fields = blank(f)
    for edge in pairwise(JOIN):
        fields[edge] += q
    for edge in pairwise(LEFT[:i+1]):
        fields[edge] -= q
    for edge in pairwise(RIGHT[:j+1]):
        fields[edge] += q
    return fields


def payments(f, q):
    """Electric payments in integer rungs, from the first pulse through routing."""
    paid = [(v+q)**2-v**2 for v in connector(f)]
    n = RUNG
    for step in paid:
        n -= step
        if not 0 <= n <= 2*RUNG:
            raise ValueError("Store exhausted")
    return paid


def gate(angle=RATE):
    """One energy fibre in the order blank followed by the five routed words."""
    empty = np.eye(6)[0]
    pair = np.array([0., 1., 1., 1., 1., 1.])/sqrt(5)
    x = np.outer(empty, pair)+np.outer(pair, empty)
    return np.eye(6)+(cos(angle)-1)*(x @ x)-1j*sin(angle)*x


def transport(f, q, side, visit):
    """Active guide price above the unoccupied arm with the same exterior."""
    path = ARM[side]
    base = blank(f)
    field = np.zeros(len(path))
    for j, e in enumerate(pairwise(path)):
        shift = (-q, q)[side]
        field[j+1] = field[j]+((base[e]+shift)**2-base[e]**2)/UNIT
    h = np.diag(field)
    if visit is not None:
        for i in range(visit, len(path)-1, 2):
            h[i:i+2, i:i+2] += RATE*np.array([[1., -1.], [-1., 1.]])
    return h


def run():
    links = waves.wiring(False)
    return dict(manifest_sha256=waves.step.PIN, archive_sha256=waves.step.DIGEST,
                paths=ARM, connector=JOIN, levels=2*RUNG+1,
                probabilities=(abs(gate()[:, 0])**2).tolist(),
                bookings=[booking(links, f) for f in FIELDS])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
