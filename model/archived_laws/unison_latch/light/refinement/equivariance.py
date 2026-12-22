"""An exact geometric obstruction on L1. No responses or simulation inputs."""

from itertools import combinations

import numpy as np
from sympy import Matrix, expand, sqrt, symbols

from ....chime import sphere
from ....unison.round_screen import geometry

CENTRE = 61
EARLY = (72, 66, 119)
LATE = (74, 73)
TRIPLES = {
    CENTRE: (0, 7, 1),
    72: (10, 0, 11),
    66: (5, 11, 0),
    119: (10, 6, 7),
    74: (11, 10, 0),
    73: (11, 0, 5),
}


def edges(faces):
    return sorted({e for f in faces for e in combinations(sorted(map(int, f)), 2)})


def gram():
    """Parent dot products, from adjacency and the regular frame."""
    adj = [set() for _ in range(12)]
    for i, j in edges(sphere.sphere(0)):
        adj[i].add(j)
        adj[j].add(i)
    c = 1 / sqrt(5)

    def dot(i, j):
        if i == j:
            return 1
        if j in adj[i]:
            return c
        return -c if adj[i] & adj[j] else -1

    return Matrix([[dot(i, j) for j in range(12)] for i in range(12)])


def contacts(faces):
    """Check that each triple denotes the claimed L1 seam in the same orbit."""
    parent = sphere.sphere(0)
    # The base triple is in reverse cyclic order on its oriented face.
    order = {
        (int(f[i]), int(f[i - 1]), int(f[i - 2])) for f in parent for i in range(3)
    }
    mid = {e: 12 + k for k, e in enumerate(edges(parent))}
    seams = edges(faces)
    if len(seams) != 120:
        raise ValueError("expected 120 contacts")
    pairs = {}
    for j, (a, b, c) in TRIPLES.items():
        if (a, b, c) not in order:
            raise ValueError("improper turn")
        e = tuple(sorted(mid[tuple(sorted((a, t)))] for t in (b, c)))
        if seams[j] != e:
            raise ValueError("wrong contact")
        pair = tuple(k for k, f in enumerate(faces) if e[0] in f and e[1] in f)
        if len(pair) != 2:
            raise ValueError("expected two homes")
        pairs[j] = pair
    return pairs


def certificate():
    """Compute the six quadratic forms and verify the sign by exact algebra."""
    pairs = contacts(sphere.sphere(1))
    G = gram()
    x, y, z = symbols("x y z", real=True)
    u = Matrix([x, y, z])
    q = {}
    for j, image in TRIPLES.items():
        cross = G.extract(TRIPLES[CENTRE], image)
        q[j] = expand((u.T * cross * u)[0])
    c = 1 / sqrt(5)
    alpha = (3 - sqrt(5)) / 2
    first = alpha * (q[72] + q[66]) / 2 + (1 - alpha) * q[119]
    second = (q[74] + q[73]) / 2
    if expand(first - second + c * alpha * (y - z) ** 2) != 0:
        raise ArithmeticError("failed equivariance identity")
    return pairs, q, alpha


def midpoint_angles():
    """Illustrate both placements numerically, separate from the proof."""
    faces = sphere.sphere(1)
    pairs = contacts(faces)
    chart = geometry.chart(faces)

    def unit(v):
        return v / np.linalg.norm(v, axis=-1, keepdims=True)

    vertices = unit(chart.xyz[chart.edges].sum(axis=1))
    centres = unit(chart.xyz[faces].sum(axis=1))
    homes = {j: unit(centres[list(pair)].sum(axis=0)) for j, pair in pairs.items()}

    def angle(v, j):
        return float(np.degrees(np.arccos(v[CENTRE] @ v[j])))

    return {j: (angle(vertices, j), angle(homes, j)) for j in EARLY + LATE}


if __name__ == "__main__":
    pairs, q, alpha = certificate()
    print("Verified weighted difference = -alpha*(y-z)^2/sqrt(5), alpha =", alpha)
    for j, angles in midpoint_angles().items():
        print(j, pairs[j], angles)
