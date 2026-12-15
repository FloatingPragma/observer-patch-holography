"""Direct current records for a lower and its upper on two disjoint contacts."""

from functools import lru_cache
from itertools import pairwise, product
from operator import index

import networkx as nx
import numpy as np

from ....reciprocal_seam.electric import ElectricField
from ...dynamics import PHASE_DENOMINATOR
from ..internal_charge.tree import OPENINGS, Tree


class Source:
    def __init__(self, *, stock=5, lead=0, opening=OPENINGS[0], bias=0, fork=False):
        if stock not in (1, 2, 3, 4, 5):
            raise ValueError("The first input must be a colour or weak single")
        t = Tree(stock=5 if stock == 5 else 1, lead=lead, split=2 if fork else 3,
                 spacing=7+lead+int(fork), opening=opening)
        if stock != 5:
            # Supplied two-single controls. Only the lower uses a strict opening.
            t.stock = stock
            t.labels[t.a], t.labels[t.keeper] = stock, 4
        self.tree, self.stock, self.fork = t, stock, fork
        self.patches = []
        background = {}
        for inlet, tip in zip(t.inlets, t.tips, strict=True):
            path = nx.shortest_path(t.graph, inlet, tip)
            if fork:
                # One lower can occupy any of the four seats. The upper stays parked.
                _, near, far = path
                first, last = len(t.graph), len(t.graph)+1
                nx.add_path(t.graph, (inlet, first, last))
                t.labels[first] = t.labels[last] = 0
                background[last, first] = index(bias)
                self.patches.append((far, last, near, first))
            else:
                near, far, first, last = path
                self.patches.append((far, near, first, last))
            background[far, near] = index(bias)
        if bias or fork:
            if np.any(t.flux()):
                raise ValueError("The opening has a residual field")
            # The meter repeats the same background on its own final edge.
            background[t.keeper, t.b] = index(bias)
            t.edges = tuple(t.graph.edges)
            t.field = ElectricField(t.edges, initial=background)
        self.parking = (t.keeper, t.b)

    def transfer(self, i, j):
        """Exchange just the endpoints using booked swaps, restoring every intermediate."""
        t = self.tree
        edges = list(pairwise(nx.shortest_path(t.graph, i, j)))
        for x, y in (*edges, *reversed(edges[:-1])):
            t.swap(x, y)

    def survey(self):
        t = self.tree
        start = t.flux()
        records = []
        for j, patch in enumerate(self.patches):
            row = []
            for e, n in product(range(2), repeat=2):
                stop = patch[2*e+n] if self.fork else patch[e]
                self.transfer(t.a, stop)
                if not self.fork:
                    self.transfer(t.keeper, patch[n+2])
                first = (patch[n], patch[2+n]) if self.fork else patch[:2]
                second = (patch[2], t.inlets[j]) if self.fork else patch[2:]
                f = t.flux()
                row.append((t.cut(j), t.field.read(*first), t.field.read(*second), f @ f))
                if not self.fork:
                    self.transfer(t.keeper, patch[n+2])
                self.transfer(t.a, stop)
            records.append(row)
        stores = []
        # Park the upper one step before B. It stays outside the guide cut.
        hold = nx.shortest_path(t.graph, t.b, t.a)[1]
        self.transfer(t.keeper, hold)
        for i in self.parking:
            self.transfer(t.a, i)
            f = t.flux()
            stores.append(f @ f)
            self.transfer(t.a, i)
        self.transfer(t.keeper, hold)
        if not np.array_equal(start, t.flux()) or any(
                x != {t.a: self.stock, t.keeper: 4}.get(j, 0) for j, x in t.labels.items()):
            raise ValueError("The transfer did not close")
        return np.array(records, dtype=int), np.array(stores)


@lru_cache(maxsize=32)
def prices(stock=5, lead=0, bias=0, fork=False):
    records, stores = Source(stock=stock, lead=lead, bias=bias, fork=fork).survey()
    if not np.all(records == records[0]) or len(set(records[0, :, 0])) != 1:
        raise ValueError("The release requires identical readings at all patches")
    values = records[0, :, -1].reshape(2, 2)
    if not np.array_equal(values[:, 0], values[:, 1]):
        raise ValueError("The second exchange changes the electric price")
    return (tuple(values[:, 0]/PHASE_DENOMINATOR), tuple(stores/PHASE_DENOMINATOR),
            int(records[0, 0, 0]))
