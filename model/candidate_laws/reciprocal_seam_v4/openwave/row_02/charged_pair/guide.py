"""One lower and one upper on the deposited Level 4 collision guide."""

from itertools import pairwise

import networkx as nx
import numpy as np

from .... import source
from ....dynamics import PHASE_DENOMINATOR, RATE
from ...rest_reference import step
from ...transfer.calendar import schedule

N = step.N
X = 98  # Even holder of the cell straddling the launch centre.
CELLS = 5
WINDOW = range(X - 4, X + 6)
DISTANT = 194
INTERIOR = range(72, 128)


def wiring(mounted=False):
    """Use the archived priority order. Route the supplied boundary conditions."""
    chart = step.wire(mounted)
    with np.load(source.RUNS / "level4-seed2026120113.npz") as archive:
        ports, _ = source.native_inputs(
            archive["neighbors"], archive["reverse"], archive["primary_rows"]
        )
    graph = nx.Graph((i, int(j)) for i, row in enumerate(ports) for _, j in row)
    graph.remove_edges_from(pairwise(step.SITES))
    return chart, graph


def exterior(graph, field):
    """Fix the exterior once with the lower at zero. Moving it writes the path only."""
    sites = step.SITES
    needed = dict.fromkeys(graph, 0)
    needed[sites[0]] = -3
    for (a, b), e in zip(pairwise(sites), field, strict=True):
        needed[a] -= e
        needed[b] += e
    held, links = [], []
    for component in nx.connected_components(graph):
        total = sum(needed[j] for j in component)
        outside = sorted(component.difference(sites))
        lowers = max(0, (total + 2)//3)
        colours = 3*lowers - total
        labels = [5]*lowers + [1 + j % 3 for j in range(colours)]
        if len(labels) > len(outside):
            raise ValueError("Insufficient held sites for this field")
        for i, label in zip(outside, labels):
            held.append([i, label])
            needed[i] = -3 if label == 5 else 1
        for a, b in reversed(list(nx.bfs_edges(graph, min(component), sort_neighbors=sorted))):
            if needed[b]:
                links.append([b, a, needed[b]])
                needed[a] += needed[b]
                needed[b] = 0
    assert not any(needed.values())
    return dict(held=sorted(held), fixed=sorted(links))


def fields(f):
    # For every launch here, links outside the central interval read zero.
    return [(-3 if j < INTERIOR.start else 0) if j not in INTERIOR
            else (f if j % 2 == 0 else -3-f) for j in range(N-1)]


def increment(f):
    return ((f+3)**2 - f**2) / PHASE_DENOMINATOR


def turn(v, active, d, g=RATE, inverse=False):
    """Apply the centred turns of calendar.py. Rows locate L, columns U."""
    a = np.asarray(active, dtype=int)
    b = a + 1
    half = d[a] / 2
    w = np.hypot(g, half)
    sign = -1 if inverse else 1
    h = np.exp(-1j*sign*g)
    left = h*np.exp(-1j*sign*half)*(np.cos(w)+1j*sign*half*np.sin(w)/w)
    right = h*np.exp(1j*sign*half)*(np.cos(w)-1j*sign*half*np.sin(w)/w)
    cross = h*1j*sign*g*np.sin(w)/w
    # Distinct links factor. On one shared link there is just one swap.
    u, t = v[a, b], v[b, a]
    stay, hop = h*np.cos(g), h*1j*sign*np.sin(g)
    v[:, a], v[:, b] = stay*v[:, a]+hop*v[:, b], hop*v[:, a]+stay*v[:, b]
    v[a], v[b] = (left[:, None]*v[a] + cross[:, None]*v[b],
                  cross[:, None]*v[a] + right[:, None]*v[b])
    v[a, b], v[b, a] = left*u+cross*t, right*t+cross*u
    v[a, a] = v[b, b] = 0


def drift(v, cost):
    v *= np.exp(-1j*cost)[:, None]


class Guide:
    def __init__(self, layers, f, g=RATE):
        self.layers = layers
        self.d = increment(np.array(fields(f)))
        self.g = g
        self.price = self.cost(np.ones(N-1))
        a, b, self.prefix = schedule(layers, N-1)
        self.phase = self.cost(a-b)
        self.target = b

    def cost(self, weights):
        cost = np.r_[0., np.cumsum(weights*self.d)]
        return cost - cost[X]

    def align(self, v, inverse=False):
        """Apply the priority conversion W or its inverse outside the free flight."""
        v = v.copy()
        if not inverse:
            drift(v, self.phase)
        for group in self.prefix[::-1] if inverse else self.prefix:
            mask = np.zeros(N-1)
            mask[group] = 1
            before = self.cost(mask*self.target)
            after = self.cost(mask*(len(self.layers)-self.target))
            drift(v, -after if inverse else before)
            turn(v, group, self.d, self.g, inverse)
            drift(v, -before if inverse else after)
        if inverse:
            drift(v, -self.phase)
        return v

    def advance(self, raw):
        for layer in self.layers:
            drift(raw, self.price/2)
            turn(raw, layer, self.d, self.g)
            drift(raw, self.price/2)

    def release(self, v, count=1):
        """Run the actual native matchings including the electric cost of each wait."""
        raw = self.align(v, inverse=True)
        for _ in range(count):
            self.advance(raw)
        return self.align(raw)
