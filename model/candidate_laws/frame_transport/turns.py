"""The least-cost levels of the framed loads on one cell and the port turns that act on them.

A port turn is a declared service of one cell. Its generator is the part of the port load of one port that the
flow of the cell leaves constant on the least-cost levels,

    T_p = sum over the framed species of (port load) x B* |p><p| B,

with ``B`` the level of least seam cost of the species. The service applies exact exponentials of these
generators. No native gate sequence is compiled for it.
"""
from __future__ import annotations

from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.linalg import block_diag, expm

from . import law

PORTS = law.PORTS


@lru_cache(maxsize=None)
def levels(species, tolerance=1e-8):
    """The levels of the seam cost of one load on the cell, least cost first: (value, orthonormal basis)."""
    values, vectors = np.linalg.eigh(law.cell_cost(species))
    cuts = [0, *(np.flatnonzero(np.diff(values) > tolerance) + 1), len(values)]
    return tuple((float(values[i:j].mean()), vectors[:, i:j]) for i, j in zip(cuts, cuts[1:]))


def code(species):
    """The level of least seam cost of one load of the species."""
    return levels(species)[0][1]


def own(basis, port):
    """B* |p><p| B: the occupation of one port inside a level."""
    return np.outer(basis[port].conj(), basis[port])


def port_turns(species=law.FRAMED):
    """The twelve turn generators on the least-cost levels of the given species, one block per species."""
    return [block_diag(*(s.load * own(code(s), port) for s in species)) for port in range(PORTS)]


def rotation_on_code(rotation, species=law.FRAMED):
    """A rotation of the cell on the least-cost levels."""
    return block_diag(*(code(s).conj().T @ law.rotation_operator(rotation, s) @ code(s) for s in species))


def coordinates(matrices):
    """The matrices as rows of real coordinates."""
    return np.array([np.r_[m.real.ravel(), m.imag.ravel()] for m in matrices])


def rank(matrices, tolerance=1e-9):
    return int(np.linalg.matrix_rank(coordinates(matrices), tol=tolerance))


def independent(matrices, tolerance=1e-9):
    """An orthonormal basis of the real span of the matrices."""
    _, singular, rows = np.linalg.svd(coordinates(matrices), full_matrices=False)
    size = matrices[0].shape[0]
    return [(row[:size * size] + 1j * row[size * size:]).reshape(size, size)
            for row in rows[:int((singular > tolerance).sum())]]


def closure(matrices):
    """A basis of the real Lie algebra that anti-Hermitian matrices generate."""
    basis = independent(list(matrices))
    full = matrices[0].shape[0] ** 2
    while len(basis) < full:
        grown = independent(basis + [a @ b - b @ a for a, b in combinations(basis, 2)])
        if len(grown) == len(basis):
            break
        basis = grown
    return basis


def centre_dimension(basis, tolerance=1e-8):
    """The dimension of the centre of the Lie algebra with the given basis."""
    brackets = np.vstack([coordinates([x @ b - b @ x for x in basis]).T for b in basis])
    return int(len(basis) - (np.linalg.svd(brackets, compute_uv=False) > tolerance).sum())


def describe(generators):
    """Rank, Lie closure, centre and the directions visible in records of a set of Hermitian generators.

    A direction is visible in records when it differs from the common phase.
    """
    anti = [-1j * g for g in generators]
    basis = closure(anti)
    with_phase = rank(basis + [1j * np.eye(generators[0].shape[0])])
    return {'rank': rank(anti), 'closure': len(basis), 'centre': centre_dimension(basis),
            'visible_in_records': len(basis) - (1 if with_phase == len(basis) else 0)}


def central_generators():
    """The three generators of the registered central-word test, read on the five levels.

    They are the centre turn of the three levels about the own state of port 0, the weak turn of the two levels
    about the own state of port 0 and the common circle, the sum of the twelve turns. The result holds the
    generators and their coefficients as real combinations of the twelve turns.
    """
    three, two = code(law.A), code(law.B)
    turns = np.array(port_turns())
    axis = three[0].conj() / np.linalg.norm(three[0])
    weak = own(two, 0) / np.trace(own(two, 0)).real - np.eye(2) / 2
    generators = [block_diag(np.eye(3) / 3 - np.outer(axis, axis.conj()), np.zeros((2, 2))),
                  block_diag(np.zeros((3, 3)), weak), turns.sum(axis=0)]
    rows, targets = coordinates(turns), coordinates(generators)
    coefficients = np.linalg.lstsq(rows.T, targets.T, rcond=1e-12)[0].T
    residual = float(np.linalg.norm(coefficients @ rows - targets, axis=1).max())
    return turns, generators, coefficients, residual


def ordered_word(turns, coefficients, angle, steps):
    """exp(i angle sum_p x_p T_p) as symmetric steps of the twelve turns in address order."""
    half = [expm(0.5j * angle * x / steps * t) for x, t in zip(coefficients, turns)]
    step = np.eye(turns[0].shape[0], dtype=complex)
    for u in half + half[::-1]:
        step = u @ step
    return np.linalg.matrix_power(step, steps)
