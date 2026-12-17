"""Fully enrolled icosahedral mesh. Exact spectral counts and boundary histories.

A vertex here labels a face potential. Each small triangle is an owner.
The edge between two vertices measures a difference of face potentials.
"""

import json
from collections import defaultdict, deque
from functools import cache
from itertools import pairwise, permutations
from math import comb


def base():
    top = [1, 2, 3, 4, 5, 1]
    bottom = [6, 7, 8, 9, 10, 6]
    for i in range(5):
        a, b = top[i : i + 2]
        c, d = bottom[i : i + 2]
        yield 0, a, b
        yield a, b, c
        yield b, c, d
        yield 11, c, d


def extensions(triangles):
    across = defaultdict(set)
    for p in triangles:
        for x, y, z in permutations(p):
            across[x, y].add(z)
    if any(len(v) != 2 for v in across.values()):
        raise ValueError("Expected a closed triangular mesh")
    return across


def extend(across, other, first, image):
    """Propagate a triangle bijection across each edge and check every image."""
    mapping = dict(zip(first, image, strict=True))
    queue = deque([first])
    visited = set()
    while queue:
        p = queue.popleft()
        key = frozenset(p)
        if key in visited:
            continue
        visited.add(key)
        for x, y, z in (p, p[1:] + p[:1], p[2:] + p[:2]):
            (u,) = across[x, y] - {z}
            (v,) = other[mapping[x], mapping[y]] - {mapping[z]}
            if u in mapping:
                if mapping[u] != v:
                    raise ValueError("Inconsistent face identification")
            else:
                mapping[u] = v
            queue.append((x, y, u))
    if len(set(mapping.values())) != len(mapping):
        raise ValueError("Identified distinct vertices")
    return mapping


@cache
def symmetry():
    across = extensions(base())
    result = [
        extend(across, across, (0, 1, 2), p) for f in base() for p in permutations(f)
    ]
    if len(result) != 120 or any(len(g) != 12 for g in result):
        raise ValueError("Incomplete base action")
    return result


class Sphere:
    def __init__(self, n):
        self.n = n
        self.ids = {}
        self.triangles = []
        self.blocks = []
        self.skeleton = set()
        self.strip = set()
        for tri in base():
            block = {}
            self.blocks.append(block)

            def vertex(i, j, tri=tri):
                key = tuple(
                    sorted(
                        (a, k) for a, k in zip(tri, (n - i - j, i, j), strict=True) if k
                    )
                )
                return self.ids.setdefault(key, len(self.ids))

            for j in range(n + 1):
                for i in range(n + 1 - j):
                    block[i, j] = vertex(i, j)
                    if not (i * j * (n - i - j)):
                        self.skeleton.add(block[i, j])
                    if j == 1 and i < n - 2:
                        self.strip.add((block[i, j], vertex(i + 1, j)))
                    if i + j < n:
                        self.triangles.append(
                            (block[i, j], vertex(i + 1, j), vertex(i, j + 1))
                        )
                    if i + j < n - 1:
                        self.triangles.append(
                            (vertex(i + 1, j), vertex(i, j + 1), vertex(i + 1, j + 1))
                        )
        self.adj = [set() for _ in self.ids]
        self.edges = set()
        for tri in self.triangles:
            for x, y, _ in permutations(tri):
                self.adj[x].add(y)
                if x < y:
                    self.edges.add((x, y))
        self.tip = self.ids[((0, n),)]
        self.strips = {tuple(sorted(e)) for e in self.strip}
        self.sides = set()
        for block in self.blocks:
            for i in range(n):
                for u, v in (
                    ((i, 0), (i + 1, 0)),
                    ((0, i), (0, i + 1)),
                    ((n - i, i), (n - i - 1, i + 1)),
                ):
                    self.sides.add(tuple(sorted((block[u], block[v]))))
        if (
            len(self.ids) != 10 * n * n + 2
            or len(self.edges) != 30 * n * n
            or len(self.sides) != 30 * n
            or len(self.strips) != 20 * max(0, n - 2)
            or self.strips & self.sides
        ):
            raise ArithmeticError("Invalid subdivision")

    def representatives(self):
        keys = list(self.ids)
        unseen = set(self.edges)
        while unseen:
            edge = min(unseen)
            orbit = set()
            for g in symmetry():
                orbit.add(
                    tuple(
                        sorted(
                            self.ids[tuple(sorted((g[a], j) for a, j in keys[i]))]
                            for i in edge
                        )
                    )
                )
            if not orbit <= unseen:
                raise ArithmeticError("Inconsistent action")
            unseen -= orbit
            yield edge, len(orbit)

    def moments(self, edge, count):
        """5 b^2 weighted moments of z = 5w. No eigenvalue approximations."""
        m = [30 // len(row) for row in self.adj]
        i, j = edge
        y = [0] * len(m)
        y[i], y[j] = m[i], -m[j]
        for _ in range(count):
            yield y[i] - y[j]
            y = [
                30 * x - d * sum(y[k] for k in row)
                for x, d, row in zip(y, m, self.adj, strict=True)
            ]


def recurrence(seq, mod):
    """Modular Berlekamp-Massey proposes an integer monic polynomial."""
    a, b = [1], [1]
    r, d, shift = 0, 1, 1
    for n, u in enumerate(seq):
        delta = (
            u + sum(x * y for x, y in zip(a[1:], reversed(seq[:n]), strict=False))
        ) % mod
        if not delta:
            shift += 1
            continue
        old = a.copy()
        a.extend([0] * (len(b) + shift - len(a)))
        scale = delta * pow(d, -1, mod) % mod
        for j, x in enumerate(b):
            a[shift + j] = (a[shift + j] - scale * x) % mod
        if 2 * r <= n:
            r, b, d, shift = n + 1 - r, old, delta, 1
        else:
            shift += 1
    return [x if x <= mod // 2 else x - mod for x in reversed(a[: r + 1])]


def remainder(p, q, mod=None):
    r = list(p)
    while r and len(r) >= len(q):
        c = (r[-1] * pow(q[-1], -1, mod)) % mod if mod else r[-1]
        if not mod and q[-1] != 1:
            raise ArithmeticError("Expected a monic divisor")
        offset = len(r) - len(q)
        for j, v in enumerate(q):
            x = r[offset + j] - c * v
            r[offset + j] = x % mod if mod else x
        while r and not r[-1]:
            r.pop()
    return r


def certify(seq):
    p = recurrence(seq, 2**1279 - 1)
    d = len(p) - 1
    if d < 1 or len(seq) < 2 * d + 1 or p[-1] != 1:
        raise ValueError("Not enough phase moments")
    # Integral of p(z)^2 under the positive response measure vanishes.
    if sum(x * sum(y * seq[i + j] for j, y in enumerate(p)) for i, x in enumerate(p)):
        raise ArithmeticError("Candidate does not annihilate the detector")
    # Numerator at infinity for sum_j mu_j/(x-z_j). No cancellation modulo
    # 65537 implies none over the rationals since the denominator is monic.
    prime = 65537
    numerator = [
        sum(p[j] * seq[j - i - 1] for j in range(i + 1, d + 1)) % prime
        for i in range(d)
    ]
    while numerator and not numerator[-1]:
        numerator.pop()
    a, b = [x % prime for x in p], numerator
    while b:
        a, b = b, remainder(a, b, prime)
    if len(a) != 1:
        raise ArithmeticError("Some frequencies could be absent")
    return p


def above(p, t):
    """The polynomial is real rooted. Count roots strictly above t."""
    q = [
        sum(comb(j, i) * p[j] * t ** (j - i) for j in range(i, len(p)))
        for i in range(len(p))
    ]
    pos = [v > 0 for v in q if v]
    return sum(u != v for u, v in pairwise(pos))


def counts(level):
    mesh = Sphere(2**level)
    size = [0, 12, 42, 160][level]
    rows = [
        (certify(list(mesh.moments(e, 2 * size + 1))), n)
        for e, n in mesh.representatives()
    ]
    common = min((p for p, _ in rows), key=len)
    if any(remainder(p, common) for p, _ in rows):
        raise ArithmeticError("Smallest spectrum is not the intersection")
    return {
        "level": level,
        "owners": len(mesh.triangles),
        "seams": sum(n for _, n in rows),
        "edge_orbits": len(rows),
        "minimum_common": len(common) - 1,
        "maximum": max(len(p) - 1 for p, _ in rows),
        "common_between_4_and_5": above(common, 20)
        - above(common, 25)
        - int(sum(x * 25**i for i, x in enumerate(common)) == 0),
    }


if __name__ == "__main__":
    print(json.dumps([counts(i) for i in (1, 2, 3)], indent=2))
