"""Geometry checks only. No simulated observations enter the proof."""

import numpy as np
from sympy import expand, sqrt, symbols

from . import equivariance as eq


def test_proper_parent_turns_and_contacts():
    pairs = eq.contacts(eq.sphere.sphere(1))
    assert pairs == {
        61: (8, 11),
        72: (17, 19),
        66: (2, 3),
        119: (32, 35),
        74: (18, 19),
        73: (1, 3),
    }
    # Recover each full permutation from the three dot products. Check
    # orientation on every parent face, independently of the orbit claim.
    faces = eq.sphere.sphere(0)
    oriented = {tuple(np.roll(f, j)) for f in faces for j in range(3)}
    G = eq.gram()
    assert G.rank() == 3
    base = eq.TRIPLES[61]
    for target in eq.TRIPLES.values():
        match = {tuple(G[i, j] for j in target): i for i in range(12)}
        perm = [match[tuple(G[i, j] for j in base)] for i in range(12)]
        assert G.extract(perm, perm) == G
        assert {tuple(perm[i] for i in f) for f in oriented} == oriented


def test_exact_weighted_average():
    _, q, alpha = eq.certificate()
    x, y, z = symbols("x y z", real=True)
    c = 1 / sqrt(5)
    S = x**2 + y**2 + z**2
    assert 0 < alpha < 1
    assert expand((1 + c) * alpha - (1 - c)) == 0
    early = (q[72] + q[66]) / 2
    late = (q[74] + q[73]) / 2
    assert expand(early - c * x**2 - (1 + c) * x * (y + z) / 2) == 0
    assert expand(q[119] - c * S - (1 - c) * y * z) == 0
    assert expand(late - c * S - (1 - c) * x * (y + z) / 2) == 0
    difference = alpha * early + (1 - alpha) * q[119] - late
    assert expand(difference + c * alpha * (y - z) ** 2) == 0


def test_two_bearings_and_comparison_steps():
    angles = eq.midpoint_angles()
    for k in (0, 1):
        assert angles[119][k] > max(angles[j][k] for j in eq.LATE)
    # Independent reach calculation on the line graph of the primal mesh.
    edges = [set(e) for e in eq.edges(eq.sphere.sphere(1))]
    seen = {eq.CENTRE}
    for step in (1, 2, 3):
        reached = {j for j, e in enumerate(edges) if any(e & edges[i] for i in seen)}
        new = (reached - seen) & set(angles)
        assert new == (set(), set(eq.EARLY), set(eq.LATE))[step - 1]
        seen = reached
