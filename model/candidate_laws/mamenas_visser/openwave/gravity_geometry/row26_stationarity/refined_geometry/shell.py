"""Reconstruct a polyhedron from surveyed distances of its triangular faces."""

from itertools import combinations
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import root

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[6]))
from model.executable_model import carrier  # noqa: E402
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402

BOARD = carrier.cell()
NATIVE_EDGES = tuple(sorted(BOARD.seams))
NATIVE_FACES = tuple(sorted(BOARD.faces()))
AXES = law.port_vectors()[0].copy()
AXES /= np.linalg.norm(AXES, axis=1)[:, None]
ANCHORS = (0, 1, 5)


def coordinates(values):
    x = np.zeros((12, 3))
    x[PORT, DIM] = values
    return x


def anchor_frame(vertices):
    a, b, c = ANCHORS
    first = vertices[b] - vertices[a]
    first = first / np.linalg.norm(first)
    third = np.cross(first, vertices[c] - vertices[a])
    third /= np.linalg.norm(third)
    return (vertices - vertices[a]) @ np.stack(
        [first, np.cross(third, first), third], axis=1
    )


REFERENCE = anchor_frame(AXES)
FREE = tuple(
    (i, j)
    for i in range(12)
    for j in range(3)
    if i != 0 and (i != 1 or j == 0) and (i != 5 or j != 2)
)
PORT, DIM = np.array(FREE).T


def residual(x, edges, squares):
    u, v = np.array(edges).T
    vertices = coordinates(x)
    delta = vertices[u] - vertices[v]
    return np.sum(delta**2, axis=1) - squares


def jacobian(x, edges, _squares=None):
    u, v = np.array(edges).T
    vertices = coordinates(x)
    delta = vertices[u] - vertices[v]
    jac = np.zeros((len(edges), 12, 3))
    jac[np.arange(len(edges)), u] = 2 * delta
    jac[np.arange(len(edges)), v] = -2 * delta
    return jac[:, PORT, DIM]


def unfolded_squared(sides, diagonal=(0, 1), tips=(5, 7)):
    """Squared alternate diagonal of two unfolded Euclidean radar triangles."""

    def edge(i, j):
        return sides[tuple(sorted((i, j)))]

    d = math.sqrt(edge(*diagonal))
    xy = []
    for tip in tips:
        a, b = (edge(tip, i) for i in diagonal)
        x = (a - b + d * d) / (2 * d)
        xy.append((x, math.sqrt(a - x * x)))
    (x, y), (u, v) = xy
    return (x - u) ** 2 + (y + v) ** 2


def triangulation(sides, flip):
    squares = dict(sides)
    faces = list(NATIVE_FACES)
    if flip:
        squares[(5, 7)] = unfolded_squared(sides)
        del squares[(0, 1)]
        faces.remove((0, 1, 5))
        faces.remove((0, 1, 7))
        faces.extend([(0, 5, 7), (1, 5, 7)])
    return tuple(sorted(squares)), tuple(sorted(faces)), squares


def oriented_faces(faces):
    """Orient outward by inherited mesh winding including the flipped kite."""
    out = []
    for a, b, c in faces:
        # The regular orientation is inherited by both triangles of a flipped kite.
        sign = np.sign(
            np.cross(REFERENCE[b] - REFERENCE[a], REFERENCE[c] - REFERENCE[a])
            @ (REFERENCE[a] - REFERENCE.mean(0))
        )
        out.append((a, b, c) if sign > 0 else (a, c, b))
    for i, j in combinations(range(12), 2):
        forward = sum((i, j) in tuple(zip(f, (f[1], f[2], f[0]))) for f in out)
        backward = sum((j, i) in tuple(zip(f, (f[1], f[2], f[0]))) for f in out)
        assert forward == backward
    return tuple(out)


def solve(sides, flip):
    edges, faces, squares = triangulation(sides, flip)
    target = np.array([squares[e] for e in edges])
    initial = REFERENCE * 1.25 / np.linalg.norm(REFERENCE[0] - REFERENCE[1])
    result = root(
        residual, initial[PORT, DIM], args=(edges, target), jac=jacobian, tol=1e-12
    )
    assert np.max(np.abs(residual(result.x, edges, target))) < 1e-10
    return coordinates(result.x), edges, oriented_faces(faces), squares


def measures(vertices, faces):
    center = vertices.mean(axis=0)
    area, volume, supports = [], [], {}
    for a, b, c in faces:
        normal = np.cross(vertices[b] - vertices[a], vertices[c] - vertices[a])
        area.append(np.linalg.norm(normal) / 2)
        volume.append(normal @ (vertices[a] - center) / 6)
        supports[tuple(sorted((a, b, c)))] = min(
            normal @ (vertices[a] - vertices[i])
            for i in range(len(vertices))
            if i not in (a, b, c)
        )
    return sum(area), sum(volume), supports


def anti_survey(vertices):
    pairs = [
        (i, int(np.argmin(AXES @ AXES[i])))
        for i in range(12)
        if i < np.argmin(AXES @ AXES[i])
    ]
    systems = []
    for a, b in pairs:
        unit = vertices[b] - vertices[a]
        unit /= np.linalg.norm(unit)
        systems.append(np.eye(3) - np.outer(unit, unit))
    blocks = np.concatenate(systems)
    targets = np.concatenate([p @ vertices[a] for (a, b), p in zip(pairs, systems)])
    center = np.linalg.lstsq(blocks, targets, rcond=None)[0]
    offsets = np.linalg.norm((blocks @ center - targets).reshape(-1, 3), axis=1)
    witnesses = []
    for (i, j), (k, last) in combinations(pairs, 2):
        cross = np.cross(vertices[j] - vertices[i], vertices[last] - vertices[k])
        witnesses.append(
            (
                (i, j, k, last),
                abs((vertices[k] - vertices[i]) @ cross) / np.linalg.norm(cross),
            )
        )
    return pairs, center, offsets, sorted(witnesses, key=lambda row: -row[1])
