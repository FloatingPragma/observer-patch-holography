"""Choose on contact and display records. Test association on every allowed jump."""

from dataclasses import dataclass
from functools import lru_cache
from itertools import permutations, product

import networkx as nx
import numpy as np

from ...charge import release
from ...passage import route


@dataclass(frozen=True)
class Junction:
    length: int
    homes: tuple
    edges: tuple
    ranks: tuple
    field: tuple
    candidates: int
    spanning: int

    def sector(self, deposited):
        k = self.length
        stock = dict.fromkeys(range(len(self.homes)), 4)
        for end in (k, 2*k):
            stock[end-1], stock[end] = 5, 0
        return release.Sector(self.edges, stock, self.field if deposited else (0,)*len(self.edges))


def stars(graph, k):
    def extend(path):
        if len(path) == k+1:
            yield path[1:]
        else:
            for z in sorted(graph[path[-1]]):
                if z not in path:
                    yield from extend((*path, z))

    for centre in sorted(graph):
        if graph.degree(centre) == 3:
            for arms in product(*(extend((centre, y)) for y in sorted(graph[centre]))):
                homes = (centre,) + sum(arms, ())
                if len(set(homes)) == len(homes):
                    yield homes


def spans(homes, k, views):
    """Integer triple product. Only tip directions relative to the junction enter."""
    centre, *tips = homes[::k]
    for view in views:
        a, b, c = [np.subtract(view[x], view[centre]) for x in tips]
        if not np.dot(a, np.cross(b, c)):
            return False
    return True


@lru_cache(maxsize=2)
def selection(k):
    if k not in (2, 3):
        raise ValueError("The two registered arm lengths are 2 and 3")
    rows = route.field_extra.registration()
    g, _ = route.enrolled(rows)
    views = route.lens.ldc(rows)["views"]
    assert len(views) == 28
    candidates = list(stars(g, k))
    eligible = [s for s in candidates if spans(tuple(route.lens.BASE+i for i in s), k, views)]
    names = min(eligible)
    assert names[0] == 785

    def link(x, y):
        return rows[x][5][rows[x][2].index(y)]

    links = []
    for j in range(1, len(names)):
        i = 0 if j % k == 1 else j-1
        x, y = names[i], names[j]
        assert link(x, y) == -link(y, x)
        links.append((g.edges[x, y]["rank"], (i, j), link(x, y)))
    ranks, edges, fields = zip(*sorted(links))
    return Junction(k, tuple(route.lens.BASE+i for i in names), edges, ranks, fields,
                    len(candidates), len(eligible))


def at(word, label):
    return tuple(i for i, a in enumerate(word) if a == label)


def pairing(sector, k):
    """Return pairs ordered by charge seat, or () for a no."""
    paths = dict(nx.all_pairs_shortest_path(nx.Graph(sector.edges)))
    for word in sector.words:
        a, b = at(word, 5)
        possible = []
        for c, d in permutations(at(word, 0)):
            p, q = paths[a][c], paths[b][d]
            if max(len(p), len(q)) <= 3 and all(len(paths[x][y]) >= k for x in p for y in q):
                possible.append(((a, c), (b, d)))
        if len(possible) > 1:
            raise ValueError("Ambiguous partners")
        yield possible[0] if possible else ()


def transport(sector, pairs):
    """Check all subsets of effective hops, including the empty one, before using amplitudes."""
    for layer in sector.layers:
        arcs = []
        for source, before in enumerate(pairs):
            if not before:
                continue
            word = sector.words[source]
            active = [e for e in layer if len({word[i] for i in sector.edges[e]}) == 2]
            for flags in product((False, True), repeat=len(active)):
                perm = list(sector.owners)
                target = source
                for flag, e in zip(flags, active, strict=True):
                    if flag:
                        i, j = sector.edges[e]
                        perm[i], perm[j] = j, i
                        target = sector.swaps[e, target]
                if not pairs[target]:
                    continue
                moved = tuple((perm[x], perm[y]) for x, y in before)
                if tuple(sorted(moved)) != pairs[target]:
                    raise ValueError("Change of partner on an accepted transition")
                arcs.append((source, target, int(moved != pairs[target])))
        yield arcs


def first_overlap(transitions):
    """First possible interference, regardless of dynamical phases. All stages allow a stay."""
    seen = [{0}, set()]
    count = 0
    while True:
        previous = [s.copy() for s in seen]
        for arcs in transitions:
            count += 1
            start = seen
            seen = [set(), set()]
            for i, j, flip in arcs:
                for parity in (0, 1):
                    if i in start[parity]:
                        seen[parity ^ flip].add(j)
            if seen[0] & seen[1]:
                return count
        if seen == previous:
            return None
