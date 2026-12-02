"""Lift oriented federation faces to actual port walks and solve their gateway phase equations."""
from collections import deque
from functools import lru_cache

import networkx as nx
import numpy as np

from model.executable_model import federation
from . import law


def _normalized(face):
    i = face.index(min(face))
    return tuple(face[i:] + face[:i])


@lru_cache(maxsize=None)
def _connector(a, b, rule):
    """Local port labels. The return walk uses the same seams in reverse."""
    if a > b:
        return _connector(b, a, rule)[::-1]
    graph = nx.Graph()
    graph.add_edges_from(law.CELL_SEAMS)
    if rule == 'tree':
        graph = nx.bfs_tree(graph, 0, sort_neighbors=sorted).to_undirected()
    paths = nx.all_shortest_paths(graph, a, b)
    return tuple((max if rule == 'last' else min)(paths))


def _residues(values, length):
    values = tuple(values)
    if len(values) != length or any(type(v) is bool or not isinstance(v, (int, np.integer)) for v in values):
        raise ValueError(f'expected {length} integer phase residues')
    return np.array([int(v) % law.MOD for v in values], dtype=int)


class Loops:
    def __init__(self, level, rule='first'):
        if rule not in ('first', 'last', 'tree'):
            raise ValueError('unknown within-cell routing rule')
        self.car = federation(level)
        self.gates = tuple(self.car.external)
        self.index = {edge: i for i, edge in enumerate(self.gates)}
        by_cell = {}
        for a, b in self.gates:
            u, v = a // law.PORTS, b // law.PORTS
            by_cell[u, v], by_cell[v, u] = (a, b), (b, a)
        self.graph = nx.Graph()
        self.graph.add_edges_from(sorted(by_cell))
        planar, embedding = nx.check_planarity(self.graph)
        if not planar or not nx.is_connected(self.graph) or len(self.graph) != self.car.cells:
            raise ValueError('expected a connected spherical cell graph')
        seen, faces = set(), []
        for a, b in sorted(by_cell):
            if (a, b) not in seen:
                face = embedding.traverse_face(a, b, seen)
                if len(set(face)) != len(face):
                    raise ValueError('a face repeats a cell')
                faces.append(face)
        self.faces = min(sorted(_normalized(f) for f in faces), sorted(_normalized(f[::-1]) for f in faces))
        n = len(self.faces)
        if n != len(self.gates) - self.car.cells + 2:
            raise ValueError('the cell faces do not give a sphere')
        self.incidence = np.zeros((n, len(self.gates)), dtype=int)
        self.walks = []
        for i, face in enumerate(self.faces):
            crossings = [by_cell[u, v] for u, v in zip(face, face[1:] + face[:1])]
            walk = [crossings[0][0]]
            for (a, b), (c, _) in zip(crossings, crossings[1:] + crossings[:1]):
                walk.append(b)
                cell, start = divmod(b, law.PORTS)
                path = _connector(start, c % law.PORTS, rule)
                walk.extend(cell * law.PORTS + port for port in path[1:])
                self.incidence[i, self.index[min(a,b), max(a,b)]] += 1 if a < b else -1
            if walk[-1] != walk[0] or any(v not in self.car.neighbours[u] for u, v in zip(walk, walk[1:])):
                raise ValueError('lift requires a missing native seam')
            self.walks.append(tuple(walk))
        if not (np.all((self.incidence == 1).sum(axis=0) == 1)
                and np.all((self.incidence == -1).sum(axis=0) == 1)):
            raise ValueError('gateway is missing an oppositely oriented traversal')
        dual = nx.Graph()
        for e, col in enumerate(self.incidence.T):
            a, b = np.flatnonzero(col)
            dual.add_edge(int(a), int(b), gate=e)
        self.tree = [(a, b, dual[a][b]['gate']) for a, b in nx.bfs_edges(dual, 0, sort_neighbors=sorted)]
        if len(self.tree) != n - 1:
            raise ValueError('gateway equations have a disconnected dual')
        self.offset = np.array([sum(law.link_units(a, b) for a, b in zip(path, path[1:])) % law.MOD
                                for path in self.walks])

    def solve(self, observed):
        """One external table in the fixed internal chart, or a failure of the sphere sum."""
        rhs = (_residues(observed, len(self.faces)) - self.offset) % law.MOD
        edges = np.zeros(len(self.gates), dtype=int)
        for parent, child, e in reversed(self.tree):
            edges[e] = self.incidence[child, e] * rhs[child] % law.MOD
            rhs[parent] = (rhs[parent] + rhs[child]) % law.MOD
        if rhs[0]:
            raise ValueError('face reports violate the sphere sum')
        return edges

    def lift_gauge(self, difference):
        """Recover the cell rephasing that gives a gateway difference, or reject an observable difference."""
        delta = _residues(difference, len(self.gates))
        potentials = {0: 0}
        pending = deque([0])
        neighbours = [[] for _ in self.graph]
        for (a, b), d in zip(self.gates, delta, strict=True):
            u, v = a // law.PORTS, b // law.PORTS
            neighbours[u].append((v, d))
            neighbours[v].append((u, -d))
        while pending:
            u = pending.popleft()
            for v, d in neighbours[u]:
                value = (potentials[u] + d) % law.MOD
                if v not in potentials:
                    potentials[v] = value
                    pending.append(v)
                elif potentials[v] != value:
                    raise ValueError('gateway difference has a nonzero cycle')
        return [int(potentials[i]) for i in range(len(self.graph))]


@lru_cache(maxsize=None)
def apparatus(walk):
    """Choose one unused bypass and a positive calibration triangle meeting the active arm."""
    start = walk[0]
    cell, port = divmod(start, law.PORTS)
    for bypass in sorted(law.cell().neighbours[port]):
        z = cell * law.PORTS + bypass
        if z in walk:
            continue
        for face in law.faces():
            if port in face and bypass not in face:
                i = face.index(port)
                tri = tuple(cell * law.PORTS + p for p in face[i:] + face[:i] + (port,))
                return z, tri
    raise ValueError('no unused bypass and calibration triangle for this walk')
