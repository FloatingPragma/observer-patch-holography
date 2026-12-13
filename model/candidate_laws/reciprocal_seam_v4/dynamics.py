"""Exact finite supports and local joint electric and exchange evolution on trees."""

from collections import deque
from math import pi
from operator import index

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ..reciprocal_seam.electric import CHARGE_THIRDS, swap_term

RATE = pi / 4
PHASE_DENOMINATOR = 108
WORK_PER_PHASE = 6


def _layers(edges):
    """Respect each holder's priority order, comparing disjoint contacts together."""
    ready = {}
    groups = []
    for k, (a, b) in enumerate(edges):
        layer = max(ready.get(a, 0), ready.get(b, 0))
        if layer == len(groups):
            groups.append([])
        groups[layer].append(k)
        ready[a] = ready[b] = layer + 1
    return tuple(tuple(g) for g in groups)


class Sector:
    """A small connected tree of enrolled bridges with fixed exterior fluxes.

    Edges are oriented and in priority order. Words follow sorted owner IDs.
    One word fixes every internal flux by the conserved boundary condition.
    """

    def __init__(self, edges, labels, flux):
        self.edges = tuple((index(a), index(b)) for a, b in edges)
        graph = nx.Graph(self.edges)
        if (
            not self.edges
            or graph.number_of_edges() != len(self.edges)
            or not nx.is_tree(graph)
        ):
            raise ValueError("Expected distinct edges of a nonempty tree")
        if (
            set(labels) != set(graph)
            or min(graph) < 0
            or max(dict(graph.degree()).values()) > 3
        ):
            raise ValueError(
                "Expected labels for exactly the owners, at most three gateways each"
            )
        self.owners = tuple(sorted(graph))
        self.initial = tuple(index(labels[h]) for h in self.owners)
        if not all(0 <= v <= 5 for v in self.initial):
            raise ValueError("Release requires vacancies and singles only")
        initial_flux = tuple(index(v) for v in flux)
        if len(initial_flux) != len(self.edges):
            raise ValueError("Supply one outward electric reading per edge")
        self.layers = _layers(self.edges)
        ends = tuple(
            (self.owners.index(a), self.owners.index(b)) for a, b in self.edges
        )

        def boundary(word, field):
            ext = [CHARGE_THIRDS[t] for t in word]
            for (i, j), e in zip(ends, field, strict=True):
                ext[i] -= e
                ext[j] += e
            return tuple(ext)

        self.exterior = boundary(self.initial, initial_flux)
        fields = {self.initial: initial_flux}
        pending = deque([self.initial])
        targets = []
        while pending:
            word = pending.popleft()
            field = fields[word]
            row = []
            for k, (i, j) in enumerate(ends):
                moved = swap_term(word[i], word[j], field[k])
                out, link = list(word), list(field)
                out[i], out[j], link[k] = moved.left, moved.right, moved.flux
                out, link = tuple(out), tuple(link)
                if out not in fields:
                    if boundary(out, link) != self.exterior:
                        raise ValueError("Exchange changed the boundary account")
                    fields[out] = link
                    pending.append(out)
                if fields[out] != link:
                    raise ValueError(
                        "Distinct electric histories need separate readings"
                    )
                row.append(out)
            targets.append(row)
        self.words = tuple(fields)
        self.fluxes = tuple(fields.values())
        lookup = {w: k for k, w in enumerate(self.words)}
        self.swaps = np.array([[lookup[w] for w in row] for row in targets]).T
        self.electric = np.array(
            [sum(x * x for x in f) / PHASE_DENOMINATOR for f in self.fluxes]
        )
        for perm in self.swaps:
            if not np.array_equal(perm[perm], np.arange(len(fields))):
                raise ValueError("The registered exchange must be an involution")

    def _generator(self, active):
        h = np.diag(self.electric)
        i = np.arange(len(self.words))
        for k in active:
            h[i, i] += RATE
            h[i, self.swaps[k]] -= RATE
        return h

    @property
    def hamiltonian(self):
        """Overlapping sum for the simultaneous control. Local for one edge."""
        return self._generator(range(len(self.edges)))

    def launch(self):
        v = np.zeros(len(self.words), complex)
        v[0] = 1
        return v

    def evolve(self, n, initial=None):
        """Return amplitudes after n matched comparisons, with no intervening readout."""
        n = index(n)
        if n < 0:
            raise ValueError("A count from release must be nonnegative")
        v = self.launch() if initial is None else np.asarray(initial, dtype=complex)
        if v.shape != (len(self.words),) or not np.isclose(
            np.vdot(v, v), 1, atol=1e-12, rtol=0
        ):
            raise ValueError("Expected normalized amplitudes on this sector")
        periods, tail = divmod(n, len(self.layers))
        step = np.eye(len(v), dtype=complex)
        for active in self.layers[: len(self.layers) if periods else tail]:
            step = expm(-1j * self._generator(active)) @ step
        if not periods:
            return step @ v
        v = np.linalg.matrix_power(step, periods) @ v
        for active in self.layers[:tail]:
            v = expm(-1j * self._generator(active)) @ v
        return v

    def distribution(self, n, initial=None):
        return dict(zip(self.words, abs(self.evolve(n, initial)) ** 2, strict=True))

    def simultaneous(self, n):
        """Counterfactual coupling across overlapping contacts within a single count."""
        v = expm(-1j * index(n) * self.hamiltonian) @ self.launch()
        return dict(zip(self.words, abs(v) ** 2, strict=True))

    def work(self, v, active):
        """Fresh charge and exchange banks for one specified live matching."""
        signs = [float(np.vdot(v, v[self.swaps[k]]).real) for k in active]
        field = WORK_PER_PHASE * float(abs(v) ** 2 @ self.electric)
        exchange = WORK_PER_PHASE * RATE * sum(1 - x for x in signs)
        return dict(
            field=field, swap_means=signs, exchange=exchange, total=field + exchange
        )
