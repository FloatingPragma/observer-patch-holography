"""One generation of side contacts and the two ends of each deposited link."""

from dataclasses import dataclass

import numpy as np

from .. import charge
from ..passage import route
from . import guides, prepare


@dataclass(frozen=True)
class Tree:
    path: guides.Guide
    leaves: tuple
    ranks: tuple
    parents: tuple
    reference: tuple

    @property
    def homes(self):
        return self.path.homes+self.leaves

    @property
    def edges(self):
        return tuple((i, j) for j, i in enumerate(self.parents, 1))

    @property
    def contacts(self):
        return sorted(range(len(self.ranks)), key=self.ranks.__getitem__)

    @property
    def groups(self):
        order = self.contacts
        edges = self.edges
        sets = charge.release.layers([edges[i] for i in order])
        return tuple(tuple(order[j] for j in group) for group in sets)

    @property
    def foot(self):
        """Seat where each branch meets the path, or the seat itself."""
        n = len(self.path.homes)
        return np.r_[np.arange(n), np.array(self.parents[n-1:], int)]

    def line(self):
        n = len(self.path.homes)
        return Tree(self.path, (), self.ranks[:n-1], self.parents[:n-1],
                    self.reference[:n-1])

    def release(self, source, *, mark=5):
        n = len(self.homes)
        if source == "alternating":
            # Parent index is its depth because every added link starts on the line.
            f = (-3+(-1)**np.array(self.parents))//2
        elif source == "deposited":
            f = np.array(self.reference)
        elif source in ("zero", "removed"):
            f = np.zeros(n-1, int)
        else:
            raise ValueError(source)
        return guides.Release(n, None, parents=self.parents, initial=f,
                              priced=source != "removed", mark=mark)


def attach(path, graph, priority, field):
    leaves, parents = [], list(range(len(path.homes)-1))
    for k, site in enumerate(path.homes):
        for other in sorted(graph[site]):
            if other not in path.homes and other not in leaves:
                parents.append(k)
                leaves.append(other)
    homes = path.homes+tuple(leaves)
    ranks, initial = [], []
    for j, i in enumerate(parents, 1):
        a, b = homes[i], homes[j]
        assert field(a, b) == -field(b, a)
        ranks.append(priority(a, b))
        initial.append(field(a, b))
    assert tuple(ranks[:len(path.ranks)]) == path.ranks
    return Tree(path, tuple(leaves), tuple(ranks), tuple(parents), tuple(initial))


def trees():
    small, large = guides.guides()
    rows = route.field_extra.registration()
    g, _ = route.enrolled(rows)
    names = {i+route.lens.BASE: row for i, row in rows.items()}

    def field(a, b):
        row = names[a]
        return row[5][row[2].index(b-route.lens.BASE)]

    graph = {i+route.lens.BASE: [j+route.lens.BASE for j in g[i]] for i in g}
    yield attach(small, graph, lambda a, b: g.edges[a-route.lens.BASE,
                                                   b-route.lens.BASE]["rank"], field)
    raw = guides.velocity.spheres.preparation(4)
    graph, ranks = guides.velocity.sphere(4)

    def electric(a, b):
        return int(raw["electric"][a, raw["neighbors"][a].tolist().index(b)])

    yield attach(large, graph, lambda a, b: ranks[frozenset((a, b))], electric)


def launch(tree):
    """Embed the original source without changing its amplitudes or reading positions."""
    path = tree.path
    n = len(tree.homes)
    x, y = guides.placements(n)
    v = np.zeros((len(x), 2), complex)
    v[(x < len(path.homes)) & (y < len(path.homes))] = prepare.flight(path)
    return v
