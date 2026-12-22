"""Exact overlap moments of the eight pair templates in the wired golden frame."""

from fractions import Fraction
from itertools import permutations

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import rotations
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import (
    pair_modes,
)

MODES = tuple(f"g{i}" for i in range(1, 9))
NORMS = (2, 2, 2, 2, 2, 2, 2, 6)
GOLDEN = (1 + np.sqrt(5)) / 2


def mult(x, y):
    """Integer coefficients of (a+b phi)(c+d phi) with phi²=phi+1."""
    a, b = x
    c, d = y
    return a * c + b * d, a * d + b * c + b * d


def matmul(left, right):
    a, b = left
    c, d = right
    return a @ c + b @ d, a @ d + b @ c + b @ d


def coefficients(values, menu):
    field_values = np.array([a + b * GOLDEN for a, b in menu])
    choices = np.argmin(abs(values[..., None] - field_values), axis=-1)
    if np.max(abs(values - field_values[choices])) > 1e-10:
        raise ValueError("Golden-frame entry is outside the exact candidate menu")
    ab = np.array(menu, dtype=int)[choices]
    return ab[..., 0], ab[..., 1]


def determinant(matrix):
    total = [0, 0]
    for perm in permutations(range(3)):
        term = (1, 0)
        for i, j in enumerate(perm):
            term = mult(term, tuple(int(v[i, j]) for v in matrix))
        odd = sum(perm[i] > perm[j] for i in range(3) for j in range(i + 1, 3))
        for k in range(2):
            total[k] += (-1) ** odd * term[k]
    return tuple(total)


def oriented_group(sector=0):
    vectors = law.port_vectors()[sector]
    coords = coefficients(
        vectors, [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]
    )
    exact, floating = [], []
    entries = [(a, b) for a in range(-2, 3) for b in range(-1, 2)]
    for perm in rotations():
        approx = np.linalg.lstsq(vectors, vectors[list(perm)], rcond=None)[0].T
        scaled = coefficients(2 * approx, entries)
        turned = matmul(scaled, tuple(v.T for v in coords))
        adjoint = matmul(scaled, tuple(v.T for v in scaled))
        if not all(
            np.array_equal(result.T, 2 * original[list(perm)])
            for result, original in zip(turned, coords, strict=True)
        ):
            raise ValueError("Rotation fails to map a wired port exactly")
        if (
            not np.array_equal(adjoint[0], 4 * np.eye(3))
            or np.any(adjoint[1])
            or determinant(scaled) != (8, 0)
        ):
            raise ValueError("Rotation is outside the proper group")
        exact.append(scaled)
        floating.append((scaled[0] + scaled[1] * GOLDEN) / 2)
    return exact, np.array(floating)


def grams(rotations_exact):
    # Drop the common phase of each imaginary antisymmetric input.
    tags = pair_modes()
    mats = []
    for tag, norm in zip(MODES, NORMS, strict=True):
        t = tags[tag].reshape(3, 3)
        real = t.imag if np.max(abs(t.imag)) > 0 else t.real
        m = np.rint(real * np.sqrt(norm)).astype(int)
        if (m * m).sum() != norm:
            raise ValueError("Tag norm changed")
        mats.append(m)
    transformed = [[] for _ in MODES]
    for rotation in rotations_exact:
        for idx, m in enumerate(mats):
            value = matmul(tuple(v @ m for v in rotation), tuple(v.T for v in rotation))
            transformed[idx].append(value)
    gram = [[[None for _ in MODES] for _ in MODES] for _ in range(4)]
    for i, m in enumerate(mats):
        for j, images in enumerate(transformed):
            sums = [[0, 0] for _ in range(4)]
            for a, b in images:
                raw = (int((a * m).sum()), int((b * m).sum()))
                squared = mult(raw, raw)
                power = (1, 0)
                for total in sums:
                    power = mult(power, squared)
                    total[0] += power[0]
                    total[1] += power[1]
            for k, (numerator, root) in enumerate(sums, 1):
                if root:
                    raise ValueError(
                        "Averaged overlap contains an unexpected golden coefficient"
                    )
                denominator = len(images) * (16 * NORMS[i] * NORMS[j]) ** k
                gram[k - 1][i][j] = Fraction(numerator, denominator)
    return gram


def classes(gram):
    groups = []
    for i, name in enumerate(MODES):
        block = [
            other
            for j, other in enumerate(MODES)
            if gram[i][i] + gram[j][j] == 2 * gram[i][j]
        ]
        if name not in block:
            raise ValueError("Template is missing from its own Gram class")
        if block not in groups:
            groups.append(block)
    return groups
