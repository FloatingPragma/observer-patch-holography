"""Represent every fixed inventory by reciprocal integer links of equal total price."""

from itertools import combinations
from operator import index

import networkx as nx
import numpy as np

from ....reciprocal_seam.electric import ElectricField, swap_term
from ...dynamics import PHASE_DENOMINATOR
from ..flux_turns import junction, turns


def rows(size):
    """From the reader towards the donors, sort occupied seats to the left."""
    return [range(k % 2, size-1, 2) for k in range(size)]


def route(word):
    """A stable choice of straight or crossed wires. It never exchanges two lowers."""
    x = list(word)
    if len(x) < 2 or not set(x) <= {0, 1}:
        raise ValueError("Use a binary occupancy on at least two seats")
    out = []
    for layer in rows(len(x)):
        y = x.copy()
        swaps = []
        for j in layer:
            if x[j:j+2] == [0, 1]:
                swaps.append(j)
                y[j:j+2] = [1, 0]
        out.append(swaps)
        x = y
    if x != sorted(x, reverse=True):
        raise ValueError("The launch requires a different inventory")
    return out


class Array:
    """Physical expansion on small arrays. Each directed wire has two links."""

    def __init__(self, size):
        if index(size) < 2:
            raise ValueError("At least two modes")
        self.size = size
        self.links = []
        self.paths = {}
        self.readers = [("end", j) for j in range(size)]
        self.layers = []
        dest = self.readers
        for k, layer in enumerate(rows(size)):
            out = [("out", k, j) for j in range(size)]
            start = [("in", k, j) for j in range(size)]
            for j in range(size):
                self.wire(out[j], dest[j])
                self.wire(start[j], out[j])
            for j in layer:
                self.wire(start[j], out[j+1])
                self.wire(start[j+1], out[j])
            self.layers.append((start, out, dest))
            dest = start
        # The first row needs only one wire per donor, leaving two gateway slots.
        self.donors = [("launch", j) for j in range(size)]
        for a, b in zip(self.donors, dest, strict=True):
            self.wire(a, b)
        self.feed = dest
        self.forks = []
        for j in range(size-1):
            h, c = ("hub", j), ("vacant", j)
            fork = tuple((h, z) for z in (self.donors[j], self.donors[j+1], c))
            self.links.extend(fork)
            self.forks.append(fork)
        if max(dict(nx.Graph(self.links).degree()).values()) > 3:
            raise ValueError("A holder exceeded the three-gateway budget")

    def wire(self, a, b):
        m = ("link", len(self.paths))
        self.paths[a, b] = ((a, m), (m, b))
        self.links.extend(self.paths[a, b])

    def selected(self, word):
        if len(word) != self.size:
            raise ValueError("Wrong detector bank")
        order = route(word)
        hot = set(range(sum(word)))
        for j in sorted(hot):
            yield self.donors[j], self.feed[j]
        for (start, out, dest), crosses in reversed(list(zip(self.layers, order, strict=True))):
            targets = set()
            for j in sorted(hot):
                end = j+int(j in crosses)
                yield start[j], out[end]
                yield out[end], dest[end]
                targets.add(end)
            hot = targets
        if sorted(hot) != list(np.flatnonzero(word)):
            raise ValueError("The arrivals disagree with the requested subset")

    def test(self, word, background=(-1, -2)):
        """Explicit native swaps and electric bills including idle edges and rollback."""
        occupied = set(self.donors[:sum(word)])
        initial = {edge: v for pair in self.paths.values()
                   for edge, v in zip(pair, background, strict=True)}
        field = ElectricField(self.links, initial=initial)
        old = field.divergence()
        history = [edge for key in self.selected(word) for edge in self.paths[key]]
        changes, signs = [], []
        slots = {u: [] for e in self.links for u in e}
        for a, b in self.links:
            slots[a].append(b)
            slots[b].append(a)
        ports = turns.sparse()

        def move(a, b):
            if a not in occupied or b in occupied:
                raise ValueError("The lower needs a vacancy")
            f = field.read(a, b)
            term = swap_term(5, 0, f)
            parity = 1
            for u, v, change in ((a, b, 3), (b, a, -3)):
                peers = slots[u]
                flux = tuple(int(field.read(u, y)) for y in peers)
                action = turns.difference(flux, ports[:len(peers)], peers.index(v), change)
                if action != turns.group().unit:
                    parity *= -1
            signs.append(parity)
            field.apply_term(a, b, term)
            occupied.remove(a)
            occupied.add(b)
            changes.append(int(term.flux**2-f**2))
            if term.flux != -field.read(b, a):
                raise ValueError("Missing reciprocal copy")

        for a, b in history:
            move(a, b)
        readings = field.divergence()
        cut = [int(readings.get(x, 0)-old.get(x, 0)) for x in self.readers]
        if cut != [-3*y for y in word] or not occupied.issubset(self.readers):
            raise ValueError("A parked seat lost its charge")
        for x in readings:
            delta = -3*(int(x in occupied)-int(x in self.donors[:sum(word)]))
            if readings[x]-old[x] != delta:
                raise ValueError("A local boundary changed")
        charge = sum(int(field.read(*e))**2 for e in self.links)
        base = sum(f*f for f in initial.values())
        if charge != base+sum(changes):
            raise ValueError("An unpriced link was left in the array")
        for a, b in reversed(history):
            move(b, a)
        if (occupied != set(self.donors[:sum(word)]) or signs != signs[::-1]
                or any(field.read(*e) != initial.get(e, 0) for e in self.links)):
            raise ValueError("The reversal left a path record")
        return dict(cut=cut, price=charge/PHASE_DENOMINATOR, base=base/PHASE_DENOMINATOR,
                    steps=len(history), max_bill=int(max(np.cumsum([0, *changes]))),
                    sign=int(np.prod(signs[:len(history)])), net=sum(changes))


def interchange(ports):
    """Swap two neighboring output modes. Exchange the two donors only if both are full."""
    p = junction.Sector(junction.EDGES, junction.START, (0,)*3)
    v = junction.prepare("parallel")
    a, _, _ = junction.arm(p, junction.CROSS, v, ports)
    b, _, _ = junction.arm(p, junction.RETURN, v, ports)
    z = np.vdot(b, a)
    if abs(abs(z)-1) > 1e-12 or abs(z.imag) > 1e-12:
        raise ValueError("The carrier did not return coherently")
    t = np.eye(4)[[0, 2, 1, 3]]
    t[-1, -1] = round(z.real)
    return t


def census(size=6):
    s = Array(size)
    bills, count = set(), 0
    for k in range(size+1):
        for subset in combinations(range(size), k):
            r = s.test([int(j in subset) for j in range(size)])
            if r["net"] or r["max_bill"] > 3 or r["base"] != r["price"]:
                raise ValueError("The paired wire did not close its price")
            bills.add(r["price"])
            count += 1
    return dict(subsets=count, edges=len(s.links), cables=len(s.paths),
                prices=sorted(bills), exchange=int(interchange(turns.sparse())[-1, -1]))
