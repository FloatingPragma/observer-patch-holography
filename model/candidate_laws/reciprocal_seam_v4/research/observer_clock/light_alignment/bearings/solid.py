"""Certify the slow response space and a volume convention on its triangle mesh."""

from collections import Counter, defaultdict
from itertools import pairwise
from math import sqrt

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh, splu

from ..pair_source import pulse

SCALE = 2**48
CUTS = (25, 29, 74, 140)


def solve(graph):
    """Generalized face eigenvalues, in nine times the squared shear frequency."""
    values, modes = eigsh(graph.laplacian.astype(float), k=10, sigma=-.001,
                          M=diags(graph.area6/6), which="LM",
                          v0=np.arange(len(graph.area6), dtype=float))
    return values[1:], modes[:, 1:]


def bands(graph):
    lap = graph.laplacian
    counts = []
    for threshold in CUTS:
        matrix = 6000*lap-diags(threshold*graph.area6, dtype=np.int64, format="csc")
        perm = splu(matrix.astype(float), permc_spec="MMD_AT_PLUS_A").perm_c
        counts.append(pulse.inertia(matrix, np.argsort(perm))-1)
    if counts[:3] != [0, 3, 3] or counts[3] < 9:
        raise ValueError("No separation certificate for the first group")
    return counts


def coordinates(graph, values, modes):
    """Audit the offered axes with integer Gram and full eigen-equation residuals."""
    q = np.rint(SCALE*modes[:, :3]).astype(np.int64)
    r = np.rint(SCALE*values[:3]).astype(np.int64)
    if not (min(r)*1000 > 25*SCALE and max(r)*1000 < 29*SCALE):
        raise ValueError("Axes outside calibration band")
    a = graph.area6.astype(object)[:, None]
    lap = graph.laplacian
    if int(abs(lap).sum(axis=1).max())*int(abs(q).max()) >= 2**63:
        raise OverflowError("Use wider exact multiplication")
    lq = (lap @ q).astype(object)
    q = q.astype(object)
    gram = q.T @ (a*q)-6*SCALE**2*np.eye(3, dtype=object)
    residual = 6*SCALE*lq-a*q*r.astype(object)
    if (sum((gram*gram).flat)*10**20 > (6*SCALE**2)**2
            or sum((residual*residual).flat)*10**22 > 6*SCALE**4):
        raise ValueError("Insufficient accuracy for the geometric certificate")
    return [tuple(x) for x in q]


def triangles(graph):
    """Preserve every three-corner report. Return the reduced surface separately."""
    edges = graph.edges.tocsr()
    faces = [set(map(int, row.indices)) for row in edges]
    neighbours = defaultdict(set)
    for ends in faces:
        for i in ends:
            neighbours[i].update(ends-{i})
    full = []
    for links in graph.ports.values():
        incident = set().union(*(faces[i] for i in links))
        if len(incident) == 3:
            full.append(tuple(sorted(incident)))
    two = {i for i, adj in neighbours.items() if len(adj) == 2}
    reduced = [tri for tri in full if two.isdisjoint(tri)]
    if {i for tri in reduced for i in tri} != set(neighbours)-two:
        raise ValueError("Lost a corner with more than two neighbours")
    return full, reduced, sorted(two)


def determinant(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))


def cover(vertices, mesh):
    """Orient outward, check the vertex links and count intersections of one ray."""
    ray = (1, 2, 3)
    turns = defaultdict(dict)
    directed = set()
    hits = total = 0
    smallest = SCALE**3
    for i, j, k in mesh:
        det = determinant(vertices[i], vertices[j], vertices[k])
        if det < 0:
            j, k, det = k, j, -det
        total += det
        smallest = min(smallest, det)
        sides = []
        for a, b, c in ((i, j, k), (j, k, i), (k, i, j)):
            if (a, b) in directed:
                raise ValueError("Fold or duplicate face")
            directed.add((a, b))
            turns[a][b] = c
            sides.append(determinant(vertices[a], vertices[b], ray))
        if 0 in sides:
            raise ValueError("Indeterminate ray test")
        hits += int(min(sides) > 0)
    if hits != 1 or any((j, i) not in directed for i, j in directed):
        raise ValueError("Surface is open or multiple")
    for around in turns.values():
        home = pos = min(around)
        for n in range(len(around)):
            pos = around[pos]
            if (pos == home) != (n+1 == len(around)):
                raise ValueError("More than one cycle at a vertex")
    if len(turns)-len(directed)//2+len(mesh) != 2:
        raise ValueError("Unexpected surface topology")
    return total, smallest


def volume(graph, values, modes):
    vertices = coordinates(graph, values, modes)
    full, mesh, removed = triangles(graph)
    total, smallest = cover(vertices, mesh)
    if (smallest*10**9 <= 4*SCALE**3 or
            any(sum(v*v for v in x)*1000**2 >= (39*SCALE)**2 for x in vertices)):
        raise ValueError("Unresolved orientation")
    radius = sqrt(18/int(graph.area6.sum()))
    unit = 6*SCALE**3
    return dict(raw=len(full), repeated=sum(n-1 for n in Counter(full).values()),
                degree_two=removed, triangles=len(mesh),
                least_determinant=smallest/SCALE**3, rms_radius=radius,
                volume=total/unit, normalized=total/unit/radius**3,
                normalized_error=len(mesh)*1e-11/(6*radius**3))
