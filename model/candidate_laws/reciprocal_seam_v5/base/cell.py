"""Twelve oriented ports, their signed pulses and charts on the five-level code, and the analyzers."""

from functools import cache
from itertools import combinations, product
from math import pi, tau

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from model.executable_model.carrier import CELL_SEAMS, isomorphism

DIM = 5
PORTS = 12
ROOT = sp.sqrt(5)
FIELD = sp.QQ.algebraic_field(ROOT, sp.I)
IDENTITY = sp.eye(DIM)
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


@cache
def field_value(value):
    return FIELD.from_sympy(value)


def exact(matrix):
    """The same matrix over Q(sqrt 5, i), where equality is decidable."""
    return DomainMatrix(
        [[field_value(sp.expand(value)) for value in row] for row in matrix.tolist()],
        matrix.shape,
        FIELD,
    )


def oriented_cell_frames():
    """Port directions of the two triplets of the cell, in registered port order."""
    golden = (1 + ROOT) / 2
    vertices = []
    for a, b in product((1, -1), (golden, -golden)):
        vertices.extend(sp.Matrix(v) for v in ((0, a, b), (a, b, 0), (b, 0, a)))
    edges = [
        (a, b)
        for a, b in combinations(range(PORTS), 2)
        if sp.expand((vertices[a] - vertices[b]).dot(vertices[a] - vertices[b])) == 4
    ]
    frame = sp.Matrix.hstack(*(vertices[p] for p in isomorphism(CELL_SEAMS, edges)))
    conjugate = frame.xreplace({ROOT: -ROOT})
    laplacian = 5 * sp.eye(PORTS)
    for a, b in CELL_SEAMS:
        laplacian[a, b] = laplacian[b, a] = -1
    for vectors, eigenvalue in ((frame, 5 - ROOT), (conjugate, 5 + ROOT)):
        assert exact(vectors * laplacian) == exact(eigenvalue * vectors)
        assert exact(vectors * vectors.T) == exact(
            sp.eye(3) * sum(vectors[:, 0].applyfunc(lambda x: x * x)) * 4
        )
    return frame, conjugate


def probe_blades():
    """All traceless Hermitian coordinates, including between the two sectors."""
    for a in range(DIM - 1):
        yield (
            f"{a}{a}-{a + 1}{a + 1}",
            IDENTITY[:, a] * IDENTITY[a, :] - IDENTITY[:, a + 1] * IDENTITY[a + 1, :],
        )
    for a, b in combinations(range(DIM), 2):
        pair = IDENTITY[:, a] * IDENTITY[b, :]
        yield f"{a}{b}_re", pair + pair.T
        yield f"{a}{b}_im", sp.I * (pair - pair.T)


def port_projectors(v, w):
    """Colour projector along one port direction and weak projector along its conjugate."""
    x, y, z = v
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return (
        (np.eye(3) - np.outer(v, v) - 1j * cross) / 2,
        (np.eye(2) + np.einsum("i,ijk->jk", w, PAULI)) / 2,
    )


def port_service():
    """Generator P - Q of every port on the five-level code."""
    slow, fast = (np.asarray(m.evalf(), dtype=float).T for m in oriented_cell_frames())
    turns = []
    for v, w in zip(slow, fast, strict=True):
        colour, weak = port_projectors(v / np.linalg.norm(v), w / np.linalg.norm(w))
        h = np.zeros((5, 5), complex)
        h[:3, :3] = colour
        h[3:, 3:] = -weak
        turns.append(h)
    return turns


def port_pulses(frames, angle=pi / 6):
    """Both signs of one finite exposure at every port."""
    pulses = {}
    for p, (v, w) in enumerate(zip(*frames, strict=True)):
        colour, weak = port_projectors(v, w)
        for sign in (1, -1):
            pulses[p, sign] = (
                np.eye(3) + np.expm1(1j * sign * angle) * colour,
                np.eye(2) + np.expm1(-1j * sign * angle) * weak,
            )
    return pulses


def chart_operators(frames, entries):
    """Turn and inverse turn of the code for each registered word of port pulses."""
    opposite = np.argmin(
        np.linalg.norm(frames[0][:, None, :] + frames[0][None, :, :], axis=2), axis=1
    )
    turns = port_pulses(frames, tau / 5)
    charts = []
    for entry in entries:
        word = min(entry["vertex_generator_words"], key=lambda w: (len(w), w))
        col, weak = np.eye(3), np.eye(2)
        for p in word:
            plus, minus = turns[p, 1], turns[opposite[p], -1]
            col, weak = minus[0] @ plus[0] @ col, minus[1] @ plus[1] @ weak
        charts.extend(((col, weak), (col.conj().T, weak.conj().T)))
    return charts
