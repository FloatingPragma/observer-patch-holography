"""Local field moments on complete Level 202 faces within the published Collider camera."""

from collections import Counter
from fractions import Fraction as F

import networkx as nx


def key(a, b):
    return (a, b) if a < b else (b, a)


def signed(orientation):
    return 1 if orientation[0] < orientation[1] else -1


def dot(left, right):
    return sum(v * right.get(k, 0) for k, v in left.items())


class Patch:
    """Join native corners across missing gateways, never close a camera boundary."""

    def __init__(self, camera, centre):
        self.rows = rows = {r[0]: r for r in camera}
        graph = nx.Graph()
        graph.add_edges_from(
            (x, y)
            for x, r in rows.items()
            for y, t in zip(r[4], r[7])
            if y is not None and t
        )
        inside = nx.node_connected_component(graph, centre)
        self.graph = graph.subgraph(inside)
        # A missing component could continue outside this survey. Abort on touching it.
        border = {x for x, r in rows.items() if None in r[4]}
        uncertain = border.copy()
        for comp in nx.connected_components(graph):
            if centre not in comp and comp & border:
                uncertain.update(comp)
        link = nx.utils.UnionFind()
        for x, row in rows.items():
            for i, (y, s, r) in enumerate(zip(row[4], row[5], row[7], strict=True)):
                at = x, i
                link[at]
                if y is None:
                    continue
                assert rows[y][4][s] == x and rows[y][5][s] == i and rows[y][7][s] == r
                link.union(at, (y, (s + 1) % 3))
                if not r or x not in inside:
                    link.union(at, (y, s))
        self.boundaries, self.area, self.touched = {}, {}, set()
        self.adjacent = {}
        self.bad = set()
        for corners in link.to_sets():
            name = min(corners)
            if any(x in uncertain for x, _ in corners):
                self.bad.add(name)
            edge = Counter()
            for x, i in corners:
                y = rows[x][4][i]
                if y is not None and self.graph.has_edge(x, y):
                    edge[key(x, y)] += signed((x, y))
                    self.adjacent[x, y] = name
            edge = {k: v for k, v in edge.items() if v}
            if name not in self.bad:
                assert len(corners) >= 5
                assert set(map(abs, edge.values())).issubset({1})
                assert not any(divergence(edge).values())
            self.boundaries[name] = edge
            self.area[name] = F(len(corners), 6)

    def curl(self, values):
        potentials = Counter()
        for (x, y), value in values.items():
            if not value:
                continue
            for a, b, f in [(x, y, value), (y, x, -value)]:
                face = self.adjacent[a, b]
                assert face not in self.bad, ("open camera", face)
                self.touched.add(face)
                potentials[face] += f
        return {f: v for f, v in potentials.items() if v}

    def apply(self, values):
        # W = C A^{-1} C^T on the registered field chart.
        out = Counter()
        for face, t in self.curl(values).items():
            factor = t / self.area[face]
            for edge, sign in self.boundaries[face].items():
                out[edge] += sign * factor
        return {e: v for e, v in out.items() if v}

    def summary(self):
        return dict(
            touched_faces=len(self.touched),
            corner_counts=dict(
                sorted(Counter(int(6 * self.area[x]) for x in self.touched).items())
            ),
            camera_radius_max=max(
                self.rows[x][1]
                for x in self.touched
                for e in self.boundaries[x]
                for x in e
            ),
        )


def divergence(field):
    out = Counter()
    for (x, y), v in field.items():
        out[x] += v
        out[y] -= v
    return out


def tree_field(setup, word, balanced=True):
    """Reconstruct all flux means for a fixed chamber including compensated exterior."""
    sites, refs, probe = setup["chain"], setup["references"], setup["probe"]
    charges = {
        x: -3 * int(bit == 5) for x, bit in zip([*sites, probe], word, strict=True)
    }
    charges.update(dict.fromkeys(refs, 1))
    tree = nx.DiGraph(setup["tree"])
    home = sites[2]
    assert nx.is_arborescence(tree) and tree.in_degree(home) == 0
    q = Counter(charges)
    out = Counter()
    for parent, child in reversed(list(nx.bfs_edges(tree, home))):
        out[key(child, parent)] = signed((child, parent)) * q[child]
        q[parent] += q[child]
    assert q[home] == 0
    if balanced:
        for i, (back, t) in enumerate(
            zip(setup["loops"], [-3, 3, -3, -3], strict=True)
        ):
            forward = [sites[i], *back]
            assert forward[0] == forward[-1] and forward[1] == sites[i + 1]
            for a, b in zip(forward, forward[1:]):
                out[key(a, b)] += signed((a, b)) * F(t, 2)
    assert divergence(out) == Counter(charges)
    return {e: F(v) for e, v in out.items() if v}


def moments(patch, field, count):
    """First 2*count moments. A kth spread suffices for the 2kth moment."""
    vector = dict(field)
    values = [dot(vector, vector)]
    for i in range(count):
        other = patch.apply(vector)
        values += [dot(vector, other), dot(other, other)]
        vector = other
    assert all(0 <= b <= 9 * a for a, b in zip(values, values[1:]))
    return values
