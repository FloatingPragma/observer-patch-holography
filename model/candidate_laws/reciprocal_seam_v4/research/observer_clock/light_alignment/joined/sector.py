"""Choose and check a commuting set of memory signs before any price is read."""

from dataclasses import dataclass

import networkx as nx
import numpy as np

from ..bearings import solid, survey
from ..interchange import fork


@dataclass(frozen=True)
class Survey:
    edges: np.ndarray
    index: np.ndarray
    turns: np.ndarray
    bridges: int
    smallest: float


def links(chart, live):
    """In increasing address order the memory contributes i to each hop."""
    records, _ = survey.acquire()
    graph = survey.reconstruct(records)
    solid.bands(graph)
    points = np.array(solid.coordinates(graph, *solid.solve(graph)), float)/solid.SCALE
    ids = {x: i for i, x in enumerate(sorted(live))}
    rows = [(k, ids[x], ids[y]) for k, (x, y) in enumerate(chart.seams)
            if x in live and y in live]
    index, a, b = np.array(rows).T
    if not np.all(a < b) or len(index) != live.number_of_edges():
        raise ValueError("Check the signed address convention")
    if any(k not in records.ports[x] or k not in records.ports[y]
           for k in index for x, y in (chart.seams[k],)):
        raise ValueError("Lost port identification")
    lines = (graph.edges @ points)[index]
    lengths = np.linalg.norm(lines, axis=1)
    bridges = {tuple(sorted(pair)) for pair in nx.bridges(live)}
    if {chart.seams[index[i]] for i in np.flatnonzero(lengths == 0)} != bridges:
        raise ValueError("The zero reports must coincide with the bridges")
    minimum = float(min(lengths[lengths > 0]))
    if minimum < .00031:
        raise ValueError("Direction outside error allowance")
    rotations = np.array([fork.half_turn(vec) if size else fork.I
                          for size, vec in zip(lengths, lines, strict=True)])
    return Survey(np.array([a, b]).T, index, 1j*rotations, len(bridges), minimum)


def word(graph, address, path):
    """Return i^p X^x Z^z for the ordered product and its target phase."""
    if path[0] != path[-1]:
        raise ValueError("Open memory route")
    x = z = phase = target = 0
    for i, j in zip(path, path[1:]):
        target += 1 if i < j else -1
        for home, other in ((i, j), (j, i)):
            axis = sorted(graph[home]).index(other)
            bit = 1 << address[home]
            # X, Y=iXZ, Z act on the left in time order.
            if axis in (1, 2):
                phase += 2*int(bool(x & bit))
                z ^= bit
            if axis in (0, 1):
                x ^= bit
            phase += int(axis == 1)
    return x, z, phase % 4, target % 4


def correction(codes, outcome):
    """Solve for local flips taking a measured pattern to the booked signs."""
    if outcome < 0 or outcome.bit_length() > len(codes):
        raise ValueError("Invalid memory result")
    basis = {}
    for j, code in enumerate(codes):
        flag = (outcome >> j) & 1
        while code and code.bit_length() in basis:
            row, value = basis[code.bit_length()]
            code ^= row
            flag ^= value
        if not code:
            raise ValueError("Dependent memory checks")
        basis[code.bit_length()] = code, flag
    flips = 0
    for key in sorted(basis):
        row, value = basis[key]
        if (row & flips).bit_count() % 2 != value:
            flips |= 1 << (key-1)
    if any((row & flips).bit_count() % 2 != ((outcome >> j) & 1)
           for j, row in enumerate(codes)):
        raise ValueError("Uncorrected sector")
    return flips


def prepare(live, outcome=0):
    """Verify the cycle signs and return a correction for each supplied record."""
    if max(dict(live.degree).values()) > 3 or not nx.is_connected(live):
        raise ValueError("Need one connected three-port domain")
    n = len(live)
    addr = {site: j for j, site in enumerate(sorted(live))}
    codes = []
    cycles = nx.cycle_basis(live, root=min(live))
    odd = 0
    for cycle in cycles:
        x, z, phase, target = word(live, addr, cycle+[cycle[0]])
        # W divided by the booked phase must be a Hermitian involution.
        if (phase-target+(x & z).bit_count()) % 2:
            raise ValueError("Incompatible phase")
        odd += len(cycle) % 2
        # Commutation with every edge is local. For each vertex, the
        # anticommuting ports must coincide at both ends of each edge.
        conflicts = set()
        for i in cycle:
            bit = 1 << addr[i]
            for j, axes in zip(sorted(live[i]), (z, x ^ z, x)):
                if axes & bit:
                    edge = min(i, j), max(i, j)
                    conflicts.symmetric_difference_update([edge])
        if conflicts:
            raise ValueError("A hop changes the cycle sector")
        codes.append((x << n) | z)
    if len(codes) != live.number_of_edges()-n+1:
        raise ValueError("Incomplete cycle survey")
    flips = correction(codes, outcome)
    return dict(cycles=len(codes), odd=odd, free=n-len(codes),
                apply_x=flips & ((1 << n)-1), apply_z=flips >> n)
