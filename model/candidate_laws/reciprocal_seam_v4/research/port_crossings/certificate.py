"""Check the closed comparisons modulo twenty from oriented triangular faces alone."""

from itertools import combinations, permutations

import numpy as np

from ..port_motion import ports
from . import transport


def units():
    """Indices (i, j) give the phase of a step from j to i for one charge third."""
    n = ports.bearings()
    edges = (n @ n.T > 0) & ~np.eye(len(n), dtype=bool)
    faces = []
    for i, j, k in combinations(range(len(n)), 3):
        if edges[i, j] and edges[j, k] and edges[k, i]:
            if np.linalg.det(n[[i, j, k]]) < 0:
                j, k = k, j
            faces.append(((i, j), (j, k), (k, i)))
    # Set zero phase on a tree. Each remaining face with one unknown fixes that edge.
    tree = [0]
    z = {}
    for i in tree:
        for j in np.flatnonzero(edges[i]):
            if j not in tree:
                tree.append(int(j))
                z[i, j] = z[j, i] = 0
    for _ in range(len(faces)):
        for f in faces:
            unknown = [x for x in f if x not in z]
            if len(unknown) == 1:
                i, j = unknown[0]
                z[i, j] = (7-sum(z.get(x, 0) for x in f)) % 20
                z[j, i] = -z[i, j] % 20
    if len(faces) != 20 or len(z) != 60 or any(sum(z[x] for x in f) % 20 != 7 for f in faces):
        raise ValueError("Inconsistent link products")
    return z


def phases(z, p):
    """Trace each input through the individual transpositions over the integers."""
    result = []
    for site in transport.IDENTITY:
        current, phase = site, 0
        for i, j in transport.schedule(p):
            if current in (i, j):
                other = j if current == i else i
                phase += z[other, current]
                current = other
        if current != p[site]:
            raise ValueError("Lost an address")
        result.append(phase % 20)
    return result


def check():
    z = units()
    count = 0
    for frame in transport.frames():
        r = {p: phases(z, p) for p in frame}
        for p, u in r.items():
            if any((u[i]+u[p[i]]) % 20 for i in transport.IDENTITY):
                raise ValueError("Two identical turns did not close")
            for (i, j), w in z.items():
                if (w+u[i]-u[j]-z[p[i], p[j]]) % 20:
                    raise ValueError("The turn changes a contact")
        for p, q in permutations(frame, 2):
            for i in transport.IDENTITY:
                left = r[p][q[i]]+r[q][i]
                right = r[q][p[i]]+r[p][i]
                if p[q[i]] != q[p[i]] or (left-right) % 20 != 10:
                    raise ValueError("The two orders do not differ by half a cycle")
                count += 1
    return count
