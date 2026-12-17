"""Fresh coherent returns. The messenger starts at a tip and the only final reader is there."""

from dataclasses import dataclass
from itertools import permutations

import networkx as nx
import numpy as np
from scipy.linalg import expm

from .. import junction, release
from ....charge import release as law


@dataclass(frozen=True)
class Route:
    k: int
    sender: int
    mirror: int

    @property
    def tree(self):
        return junction.selection(self.k)

    @property
    def path(self):
        return nx.shortest_path(nx.Graph(self.tree.edges), self.sender, self.mirror)

    def cut(self, n):
        """Link index and orientation for cut n, numbered from one along the trip."""
        a, b = self.path[n-1:n+1]
        if (a, b) in self.tree.edges:
            return self.tree.edges.index((a, b)), 1
        return self.tree.edges.index((b, a)), -1

    def prepare(self, mark, n=None):
        stock = dict.fromkeys(range(len(self.tree.homes)), 0)
        stock[self.sender] = mark
        field = list(self.tree.field)
        if n is not None:
            e, sign = self.cut(n)
            field[e] += sign*{5: 1, 1: -3, 4: 1}[mark]
        return law.Sector(self.tree.edges, stock, field)

    def events(self):
        """For the held clocks only. Index a visit by the completed local record."""
        groups = law.layers(self.tree.edges)
        cycle = len(groups)
        which = {e: t+1 for t, group in enumerate(groups) for e in group}
        path = [self.cut(n)[0] for n in range(1, len(self.path))]
        now = 0
        stamps = []
        for e in path+path[::-1]:
            now += 1+(which[e]-now-1) % cycle
            stamps.append(now)
        return tuple(zip(stamps[:len(path)], stamps[:len(path)-1:-1], strict=True))


def routes():
    for k in (2, 3):
        for sender, mirror in permutations((k, 2*k, 3*k), 2):
            yield Route(k, sender, mirror)


def field_pair(s, trip, n, mark):
    """Two oriented link reports from sharp copies with the same exterior."""
    index, sign = trip.cut(n)
    answers = {}
    for w, fields in zip(s.words, s.fluxes, strict=True):
        if w.index(mark) in trip.path[n-1:n+1]:
            answers[w.index(mark)] = sign*fields[index]
    a, b = trip.path[n-1:n+1]
    return [int(answers[a]), int(answers[b])]


def operators(s, *, active_only=False, generator=False):
    """Reorder each release into the seats' order. The alternative omits idle prices."""
    order = np.argsort([next(i for i, t in enumerate(w) if t) for w in s.words])
    if generator:
        ops = [expm(-1j*s._generator(layer)) for layer in s.layers]
    else:
        ops = [u.toarray() for u in release.gates(s)]
    for u, layer in zip(ops, s.layers, strict=True):
        if active_only:
            idle = [e for e in range(len(s.edges)) if e not in layer]
            cost = (np.array(s.fluxes)[:, idle]**2).sum(axis=1)/law.PHASE_DENOMINATOR
            u = u*np.exp(1j*cost)
        yield u[np.ix_(order, order)]


def phases(intervals):
    return np.exp(2j*np.pi*np.arange(2*intervals+1)/(2*intervals+1))


def questions(trip, turns, intervals, *, copied=False, absorb=False):
    """The two phase tags operate on local service only. No path or arrival key enters."""
    phases_a = phases(intervals)
    n = len(phases_a)
    psi = np.zeros((len(trip.tree.homes), 2*n), complex)
    psi[trip.sender] = 1
    visits = 0
    schedule = law.layers(trip.tree.edges)
    while True:
        for u, active in zip(turns, schedule, strict=True):
            seats = {i for e in active for i in trip.tree.edges[e]}
            if copied:
                psi = abs(u)**2 @ psi
            else:
                psi = u @ psi
                if trip.mirror in seats:
                    psi[trip.mirror, n:] *= 0 if absorb else -1
            if trip.sender in seats:
                if visits == intervals:
                    answer = psi[trip.sender]
                    return (answer.real if copied else abs(answer)**2).reshape(2, n)
                if not copied:
                    psi[trip.sender] *= np.tile(phases_a, 2)
                visits += 1


def direct(trip, s, mark):
    """Independent first-return calculation by products of scalar path factors."""
    events = trip.events()
    path = trip.path
    groups = law.layers(s.edges)
    jumps = {out: (path[j], path[j+1]) for j, (out, _) in enumerate(events)}
    jumps.update({back: (path[j+1], path[j]) for j, (_, back) in enumerate(events)})
    fields = {w.index(mark): np.asarray(f) for w, f in zip(s.words, s.fluxes, strict=True)}

    def weight(x, y, group):
        g = law.RATE
        f = fields[x]
        phase = np.exp(-1j*int(f @ f)/law.PHASE_DENOMINATOR)
        for e in group:
            if x not in s.edges[e]:
                continue
            z = sum(s.edges[e])-x
            delta = (fields[z][e]**2-f[e]**2)/(2*law.PHASE_DENOMINATOR)
            omega = np.hypot(g, delta)
            factor = 1j*np.sin(omega)/omega
            assert y in (x, z)
            return phase*np.exp(-1j*(g+delta))*(
                g*factor if y == z else np.cos(omega)+delta*factor)
        assert x == y
        return phase

    x = trip.sender
    relative = 1.
    for count in range(events[0][0], events[0][1]+1):
        a, b = jumps.get(count, (x, x))
        assert x == a
        active = groups[(count-1) % len(groups)]
        relative *= weight(x, b, active)*np.conj(weight(trip.sender, trip.sender, active))
        x = b
    assert x == trip.sender
    return relative
