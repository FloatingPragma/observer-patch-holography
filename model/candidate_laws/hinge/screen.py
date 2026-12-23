"""The screen at any level: homes, sides and corners of the refined icosahedron.

A home is a triangle. A side is shared by two homes and joins two corners.
Five homes meet at each of the twelve original corners and six at every other
corner. Level 0 has 20 homes; each level splits every home into four.

Everything is held in arrays, so Level 9 (5,242,880 homes) fits in memory.
Positions on the unit sphere are for the analysis. The law reads only which
home touches which side and corner.
"""

import numpy as np

FACES = (
    (0, 1, 2), (0, 3, 1), (0, 2, 4), (0, 6, 3), (0, 4, 6),
    (1, 5, 2), (1, 3, 7), (1, 7, 5), (2, 8, 4), (2, 5, 8),
    (3, 6, 9), (3, 9, 7), (4, 10, 6), (4, 8, 10), (5, 7, 11),
    (5, 11, 8), (6, 10, 9), (7, 9, 11), (8, 11, 10), (9, 10, 11),
)


def _icosahedron_points():
    """Corner directions from the contact pattern, oriented by the faces."""
    adjacency = np.zeros((12, 12))
    for a, b, c in FACES:
        for i, j in ((a, b), (b, c), (c, a)):
            adjacency[i, j] = adjacency[j, i] = 1
    values, vectors = np.linalg.eigh(adjacency)
    block = vectors[:, np.isclose(values, np.sqrt(5))]
    points = block / np.linalg.norm(block, axis=1, keepdims=True)
    if np.linalg.det(points[list(FACES[0])]) < 0:
        points[:, 2] *= -1
    assert all(np.linalg.det(points[list(t)]) > 0 for t in FACES)
    return points


def _refine(homes, corners, points):
    a, b, c = homes.T
    ends = np.stack([a, b, b, c, c, a], 1).reshape(-1, 3, 2)
    code = ends.min(2) * corners + ends.max(2)
    unique, inverse = np.unique(code, return_inverse=True)
    x, y, z = (corners + inverse.reshape(code.shape)).T
    children = np.stack([a, x, z, b, y, x, c, z, y, x, y, z], 1).reshape(-1, 3)
    extra = points[unique // corners] + points[unique % corners]
    extra /= np.linalg.norm(extra, axis=1, keepdims=True)
    return children, corners + len(unique), np.vstack([points, extra])


class Screen:
    """Which home touches which side and corner.

    homes[h]      the three corners of home h, counterclockwise from outside.
    across[h, k]  the home on the other side of side k of h. Side k joins
                  corners homes[h, k] and homes[h, (k + 1) % 3].
    back[h, k]    the number of that same side in the neighbour.
    The directed step h -> across[h, k] belongs to the ring of corner
    homes[h, k]: those steps circle the corner once.
    """

    def __init__(self, level):
        homes = np.array(FACES, dtype=np.int64)
        points = _icosahedron_points()
        corners = 12
        for _ in range(level):
            homes, corners, points = _refine(homes, corners, points)
        self.level, self.homes, self.points = level, homes, points
        self.n_homes, self.n_corners = len(homes), corners
        self.n_sides = 3 * self.n_homes // 2
        assert self.n_corners - self.n_sides + self.n_homes == 2
        first, second = homes, np.roll(homes, -1, axis=1)
        forward = (first * corners + second).ravel()
        order = np.argsort(forward, kind="stable")
        self._code, self._slot = forward[order], order
        match = np.searchsorted(self._code, (second * corners + first).ravel())
        assert np.array_equal(self._code[match], (second * corners + first).ravel())
        twin = self._slot[match]
        self.across = (twin // 3).reshape(-1, 3)
        self.back = (twin % 3).reshape(-1, 3)
        h = np.arange(self.n_homes)[:, None]
        assert np.array_equal(self.across[self.across, self.back], np.broadcast_to(h, (self.n_homes, 3)))
        self.ring_size = np.bincount(homes.ravel(), minlength=corners)
        assert set(np.unique(self.ring_size)) <= {5, 6}
        assert np.count_nonzero(self.ring_size == 5) == 12

    def slot(self, corner, other):
        """Home and side number of the directed step in corner's ring that faces other."""
        code = np.asarray(corner) * self.n_corners + np.asarray(other)
        at = np.searchsorted(self._code, code)
        assert np.array_equal(self._code[at], code)
        return self._slot[at] // 3, self._slot[at] % 3

    def sides(self):
        """Each side once, as (home, side number) with home below its neighbour."""
        h, k = np.nonzero(np.arange(self.n_homes)[:, None] < self.across)
        return h, k

    def corner_links(self):
        """Neighbouring corners in rows (corner, other), sorted by corner then other."""
        return self._code // self.n_corners, self._code % self.n_corners

    def centres(self):
        z = self.points[self.homes].sum(axis=1)
        return z / np.linalg.norm(z, axis=1, keepdims=True)
