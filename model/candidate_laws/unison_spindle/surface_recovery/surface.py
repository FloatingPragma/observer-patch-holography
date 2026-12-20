"""What closed triangular surface, if any, do the anonymous responses specify?"""

from itertools import permutations

import numpy as np


def connected(neighbors):
    start = next(iter(neighbors))
    reached = {start}
    pending = [start]
    while pending:
        for v in neighbors[pending.pop()]:
            if v not in reached:
                reached.add(v)
                pending.append(v)
    return reached == set(neighbors)


class Surface:
    """Complete each triangle of the measured simple graph, then test the links."""

    def __init__(self, signs):
        self.signs = signs
        n, m = signs.shape
        if not n or not np.isin(signs, [-1, 0, 1]).all():
            raise ValueError('expected a signed incidence array')
        self.neighbors = [set() for _ in range(n)]
        self.contact = {}
        for j in range(m):
            pair = tuple(np.flatnonzero(signs[:, j]).tolist())
            if len(pair) != 2 or pair in self.contact:
                raise ValueError('incomplete or repeated pair')
            x, y = pair
            self.neighbors[x].add(y)
            self.neighbors[y].add(x)
            self.contact[pair] = j
        if not connected(dict(enumerate(self.neighbors))):
            raise ValueError('disconnected measurements')
        self.third = {}
        self.faces = []
        for x, y in self.contact:
            common = self.neighbors[x] & self.neighbors[y]
            if len(common) != 2:
                raise ValueError('edge without two triangles')
            self.third[x, y] = self.third[y, x] = common
            self.faces.extend((x, y, z) for z in common if z > y)
        self.faces.sort()
        for v, adjacent in enumerate(self.neighbors):
            link = {w:self.third[v, w] for w in adjacent}
            if not connected(link):
                raise ValueError('multiple link cycles')
        self.euler = n-m+len(self.faces)
        self.degree = np.array(list(map(len, self.neighbors)))
        # Require a choice of loop signs giving one plus and one minus at each edge.
        self.orientation = np.zeros(n, int)
        self.orientation[0] = 1
        pending = [0]
        while pending:
            x = pending.pop()
            for y in self.neighbors[x]:
                k = self.contact[min(x, y), max(x, y)]
                direction = -self.orientation[x]*int(signs[x, k])*int(signs[y, k])
                if self.orientation[y] == 0:
                    self.orientation[y] = direction
                    pending.append(y)
                elif self.orientation[y] != direction:
                    raise ValueError('inconsistent measured signs')

    def extend(self, other, target):
        """The image of one ordered triangle fixes the third vertex over every next edge."""
        source = self.faces[0]
        image, used = dict(zip(source, target, strict=True)), set(target)
        if any(self.degree[x] != other.degree[y] for x, y in image.items()):
            return None
        pending = [source]
        visited = set()
        while pending:
            a, b, c = pending.pop()
            for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
                edge = min(x, y), max(x, y)
                if edge in visited:
                    continue
                visited.add(edge)
                v, = self.third[x, y]-{z}
                w, = other.third[image[x], image[y]]-{image[z]}
                if v in image:
                    if image[v] != w:
                        return None
                elif w in used or self.degree[v] != other.degree[w]:
                    return None
                else:
                    image[v] = w
                    used.add(w)
                pending.append((x, y, v))
        if len(used) != len(self.neighbors):
            raise ValueError('disconnected triangle adjacency')
        if any(image[x] not in other.neighbors[image[y]] for x, y in self.contact):
            return None
        return [image[k] for k in range(len(image))]

    def maps(self, other):
        if self.signs.shape != other.signs.shape or len(self.faces) != len(other.faces):
            raise ValueError('different survey sizes')
        maps = []
        for face in other.faces:
            for target in permutations(face):
                image = self.extend(other, target)
                if image is not None:
                    maps.append(image)
        return np.array(maps, dtype=int).reshape(-1, len(self.neighbors))
