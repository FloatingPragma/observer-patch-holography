"""The screen: homes, sides and corners of the refined icosahedron.

The triangles and their refinement are those of Return Vote
(`return_vote/frames.py` and `return_vote/screen.py`). A home is a triangle,
a side is shared by two homes and joins two corners, and five or six homes
meet at a corner. Positions are used by the analysis only. The law reads
which home touches which side and corner.
"""

import numpy as np

# Return Vote's oriented faces.
FACES = (
    (0, 1, 2), (0, 3, 1), (0, 2, 4), (0, 6, 3), (0, 4, 6),
    (1, 5, 2), (1, 3, 7), (1, 7, 5), (2, 8, 4), (2, 5, 8),
    (3, 6, 9), (3, 9, 7), (4, 10, 6), (4, 8, 10), (5, 7, 11),
    (5, 11, 8), (6, 10, 9), (7, 9, 11), (8, 11, 10), (9, 10, 11),
)
TETRAHEDRON = ((0, 1, 2), (0, 3, 1), (0, 2, 3), (1, 3, 2))
OCTAHEDRON = (
    (0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 1),
    (5, 2, 1), (5, 3, 2), (5, 4, 3), (5, 1, 4),
)
BIPYRAMID = ((0, 1, 2), (0, 2, 3), (0, 3, 1), (4, 2, 1), (4, 3, 2), (4, 1, 3))


def _edges(triangle):
    a, b, c = triangle
    return (a, b), (b, c), (c, a)


def refine(triangles):
    """Return Vote's refinement: every triangle gets four children."""
    edges = {tuple(sorted(e)) for t in triangles for e in _edges(t)}
    mids = {e: i for i, e in enumerate(sorted(edges), max(map(max, triangles)) + 1)}
    children = []
    for a, b, c in triangles:
        x, y, z = (mids[tuple(sorted(e))] for e in _edges((a, b, c)))
        children.extend(((a, x, z), (b, y, x), (c, z, y), (x, y, z)))
    return children, mids


def _icosahedron_points():
    """Corner directions from the contact pattern alone, oriented by the faces."""
    adjacency = np.zeros((12, 12))
    for t in FACES:
        for a, b in _edges(t):
            adjacency[a, b] = adjacency[b, a] = 1
    values, vectors = np.linalg.eigh(adjacency)
    block = vectors[:, np.isclose(values, np.sqrt(5))]
    assert block.shape == (12, 3)
    points = block / np.linalg.norm(block, axis=1, keepdims=True)
    a, b, c = FACES[0]
    if np.linalg.det(points[[a, b, c]]) < 0:
        points[:, 2] *= -1
    assert all(np.linalg.det(points[list(t)]) > 0 for t in FACES)
    return points


class Screen:
    """Which home touches which side and corner."""

    def __init__(self, triangles, points=None, level=None):
        self.level = level
        self.homes = [tuple(t) for t in triangles]
        ends = sorted({tuple(sorted(e)) for t in self.homes for e in _edges(t)})
        self.side_ends = ends
        self.side_of = {e: i for i, e in enumerate(ends)}
        self.corners = sorted({a for t in self.homes for a in t})
        assert self.corners == list(range(len(self.corners)))
        self.home_sides = [
            tuple(self.side_of[tuple(sorted(e))] for e in _edges(t)) for t in self.homes
        ]
        self.home_corners = self.homes
        self.side_homes = [[] for _ in ends]
        for h, sides in enumerate(self.home_sides):
            for e in sides:
                self.side_homes[e].append(h)
        assert all(len(x) == 2 for x in self.side_homes)
        self.side_homes = [tuple(x) for x in self.side_homes]
        self.corner_sides = [[] for _ in self.corners]
        for e, (a, b) in enumerate(ends):
            self.corner_sides[a].append(e)
            self.corner_sides[b].append(e)
        self.corner_homes = [[] for _ in self.corners]
        for h, t in enumerate(self.homes):
            for a in t:
                self.corner_homes[a].append(h)
        self.corner_sides = [tuple(x) for x in self.corner_sides]
        self.corner_homes = [tuple(x) for x in self.corner_homes]
        self.n_homes, self.n_sides, self.n_corners = len(self.homes), len(ends), len(self.corners)
        assert self.n_corners - self.n_sides + self.n_homes == 2
        self.neighbours = [
            tuple(g for e in self.home_sides[h] for g in self.side_homes[e] if g != h)
            for h in range(self.n_homes)
        ]
        self.corner_neighbours = [
            tuple(b if a == c else a for a, b in (ends[e] for e in self.corner_sides[c]))
            for c in self.corners
        ]
        self.points = None if points is None else np.asarray(points, float)

    @classmethod
    def icosahedral(cls, level):
        triangles, points = list(FACES), _icosahedron_points()
        for _ in range(level):
            triangles, mids = refine(triangles)
            extra = np.zeros((len(mids), 3))
            for (a, b), i in mids.items():
                extra[i - len(points)] = points[a] + points[b]
            points = np.vstack([points, extra / np.linalg.norm(extra, axis=1, keepdims=True)])
        return cls(triangles, points, level)

    @classmethod
    def small(cls, name):
        return cls({"tetrahedron": TETRAHEDRON, "octahedron": OCTAHEDRON, "bipyramid": BIPYRAMID}[name])

    def home_centres(self):
        z = self.points[np.array(self.homes)].sum(axis=1)
        return z / np.linalg.norm(z, axis=1, keepdims=True)

    def ring(self, corner):
        """The sides and homes around a corner in the order a vote passes them."""
        homes = list(self.corner_homes[corner])
        order = [homes[0]]
        while len(order) < len(homes):
            (nxt,) = [
                g for g in self.neighbours[order[-1]]
                if g in homes and g not in order
            ][:1] or [None]
            order.append(nxt)
        sides = []
        for i, h in enumerate(order):
            g = order[(i + 1) % len(order)]
            (e,) = set(self.home_sides[h]) & set(self.home_sides[g]) & set(self.corner_sides[corner])
            sides.append(e)
        return order, sides

    def hops(self, graph):
        """All shortest contact distances on a neighbour table."""
        n = len(graph)
        out = np.full((n, n), -1, int)
        for s in range(n):
            out[s, s] = 0
            frontier = [s]
            while frontier:
                nxt = []
                for i in frontier:
                    for j in graph[i]:
                        if out[s, j] < 0:
                            out[s, j] = out[s, i] + 1
                            nxt.append(j)
                frontier = nxt
        return out

    def path(self, graph, a, b):
        """One shortest path between two corners or two homes."""
        seen, frontier = {a: None}, [a]
        while b not in seen:
            nxt = []
            for i in frontier:
                for j in graph[i]:
                    if j not in seen:
                        seen[j] = i
                        nxt.append(j)
            frontier = nxt
        out = [b]
        while out[-1] != a:
            out.append(seen[out[-1]])
        return out[::-1]

    def side_between_corners(self, a, b):
        return self.side_of[tuple(sorted((a, b)))]

    def side_between_homes(self, g, h):
        (e,) = set(self.home_sides[g]) & set(self.home_sides[h])
        return e


if __name__ == "__main__":
    for level in range(4):
        s = Screen.icosahedral(level)
        valence = sorted({len(x) for x in s.corner_sides})
        print(level, s.n_homes, s.n_sides, s.n_corners, valence)
