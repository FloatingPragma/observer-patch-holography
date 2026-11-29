"""Intrinsic triangle areas, enclosed mesh volume and the native cell's two seam classes."""

from itertools import combinations, product
from math import atanh, sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[6]))
from model.candidate_laws.mamenas_visser import candidate  # noqa: E402

VECTORS = candidate.port_vectors()[0]
EDGES = np.asarray(sorted(candidate.LABELLING), dtype=int)
EDGE_SET = {tuple(e) for e in EDGES}
MATCH = np.asarray(
    [np.argmin(abs(VECTORS[i])) == np.argmin(abs(VECTORS[j])) for i, j in EDGES]
)
CENTER = 45 / 32
GAIN = 9 / 32


def oriented_faces():
    result = []
    for i, j, k in combinations(range(12), 3):
        if {(i, j), (i, k), (j, k)} <= EDGE_SET:
            if np.dot(VECTORS[i], np.cross(VECTORS[j], VECTORS[k])) < 0:
                j, k = k, j
            result.append((i, j, k))
    return np.asarray(result)


FACES = oriented_faces()


def edge_lengths(points):
    e = points[EDGES[:, 0]] - points[EDGES[:, 1]]
    return np.sqrt(np.sum(e * e, axis=1))


def rigidity(points):
    v = points[EDGES[:, 0]] - points[EDGES[:, 1]]
    v /= np.linalg.norm(v, axis=1)[:, None]
    j = np.zeros((30, 12, 3))
    j[np.arange(30), EDGES[:, 0]] = v
    j[np.arange(30), EDGES[:, 1]] = -v
    return j.reshape((30, 36))


def surface(points):
    a, b, c = (points[FACES[:, j]] for j in range(3))
    normal = np.cross(b - a, c - a)
    return np.array(
        [
            np.sum(np.sqrt(np.sum(normal * normal, axis=1))) / 2,
            np.sum(a * np.cross(b, c)) / 6,
        ]
    )


def coordinates(u, v):
    """Six matched edges have length u, the other twenty-four have length v."""
    a = u / 2
    b = (a + np.sqrt(2 * v * v - 3 * a * a)) / 2
    return np.sign(VECTORS) * np.where(
        abs(VECTORS) < 0.5, 0, np.where(abs(VECTORS) < 1.2, a, b)
    )


def orbit_geometry(u, v):
    """Exact smooth expressions, known independently of the sector entropy."""
    a = u / 2
    r = np.sqrt(2 * v * v - 3 * a * a)
    b = (a + r) / 2
    s = np.sqrt(4 * v * v - u * u)
    area = 2 * sqrt(3) * v * v + 3 * u * s
    vol = 4 * (a**3 + b**3) / 3 + 4 * a * b * b
    au, av = 3 * (s - u * u / s), 4 * sqrt(3) * v + 12 * u * v / s
    vu = 2 * (a * a + b * b) + (4 * b * b + 8 * a * b) * (1 - 3 * a / r) / 4
    vv = (4 * b * b + 8 * a * b) * v / r
    return area, vol, au, av, vu, vv


def price(rho, u=None, v=CENTER, gain=GAIN):
    if u is None:
        u = CENTER + GAIN * rho
    area, vol, au, av, vu, vv = orbit_geometry(u, v)
    slope = au - av * vu / vv
    eta = 6 * atanh(rho) / (gain * slope)
    return np.array([eta, eta * av / vv])


def reconstruct(lengths, start):
    p = start.copy()
    for _ in range(12):
        error = lengths - edge_lengths(p)
        if np.max(abs(error)) < 5e-14:
            return p
        step, _, rank, _ = np.linalg.lstsq(rigidity(p), error, rcond=None)
        if rank != 30:
            raise ValueError("Degenerate surface reconstruction")
        p += step.reshape(12, 3)
    raise ValueError("Clock lengths did not close on the reference branch")


def geometry_gradient(points):
    steps = np.eye(36).reshape(36, 12, 3) * 1e-23j
    shape_xyz = np.stack([surface(points + h).imag / 1e-23 for h in steps])
    fit, _, rank, _ = np.linalg.lstsq(rigidity(points).T, shape_xyz, rcond=None)
    if rank != 30 or np.max(abs(rigidity(points).T @ fit - shape_xyz)) > 1e-10:
        raise ValueError("Shape differential did not descend to measured lengths")
    return fit.T


def verify_orbits():
    if len(FACES) != 20 or MATCH.sum() != 6 or len(set(EDGES[MATCH].ravel())) != 12:
        raise ValueError("Native cell lacks the registered six disjoint seams")
    actions = []
    for offset in range(3):
        for flips in product((-1.0, 1.0), repeat=3):
            permuted = np.roll(VECTORS, offset, axis=1) * flips
            ids = [
                next(i for i, s in enumerate(VECTORS) if np.array_equal(s, t))
                for t in permuted
            ]
            transform = [tuple(sorted((ids[i], ids[j]))) for i, j in EDGES]
            if set(transform) != EDGE_SET:
                raise ValueError("Port action breaks the native cell")
            actions.append(transform)
    orbits = [
        set(tuple(edge) for edge in EDGES[MATCH == kind]) for kind in (True, False)
    ]
    for i, e in enumerate(EDGES):
        if {action[i] for action in actions} != orbits[0 if MATCH[i] else 1]:
            raise ValueError("Additional seam orbit")
    return len(actions)


def modular_rank(rho_num, rho_den):
    """Both embeddings give rank 30 over a finite field, certifying real rigidity."""
    for prime in (1009, 1013, 1019, 1021, 1031, 1033):

        def div(n, d):
            return n * pow(int(d), -1, prime) % prime

        c = div(45, 32)
        k = div(9, 32)
        u = (c + k * div(rho_num, rho_den)) % prime
        a = div(u, 2)
        disc = (2 * c * c - 3 * a * a) % prime
        roots = [i for i in range(prime) if i * i % prime == disc]
        if len(roots) != 2:
            continue
        ranks = []
        for root in roots:
            b = div(a + root, 2)
            pts = np.sign(VECTORS).astype(int) * np.where(
                abs(VECTORS) < 0.5, 0, np.where(abs(VECTORS) < 1.2, a, b)
            )
            matrix = np.zeros((30, 36), dtype=int)
            for n, (i, j) in enumerate(EDGES):
                v = pts[i] - pts[j]
                matrix[n, 3 * i : 3 * i + 3] = v
                matrix[n, 3 * j : 3 * j + 3] = -v
            matrix %= prime
            rank = 0
            for col in range(36):
                hits = np.flatnonzero(matrix[rank:, col])
                if not hits.size:
                    continue
                row = rank + hits[0]
                matrix[[rank, row]] = matrix[[row, rank]]
                pivot = matrix[rank] * pow(int(matrix[rank, col]), -1, prime) % prime
                matrix[rank + 1 :] = (
                    matrix[rank + 1 :] - matrix[rank + 1 :, col, None] * pivot
                ) % prime
                rank += 1
                if rank == 30:
                    break
            ranks.append(rank)
        if ranks == [30, 30]:
            return {"prime": prime, "roots": roots, "ranks": ranks}
    raise ValueError("No nonzero full-rank minor certified")
