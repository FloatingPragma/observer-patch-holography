"""Exact native matrix entries on fixed-inventory prefixes of the electric guide."""

from dataclasses import dataclass
from functools import cache
from itertools import combinations
from math import comb

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.executable_model.carrier import federation

from ..row_20_electric.experiment import guide
from . import measure


@dataclass(frozen=True)
class WallSector:
    dimers: int
    endpoint: int
    wall_limit: int
    diagonal_reference: float
    walls: np.ndarray
    operator: csr_matrix
    outside_walls: np.ndarray
    outside: csr_matrix


@cache
def geometry(n):
    if n % 2 or not 2 <= n <= 30:
        raise ValueError("The prefix must retain the two-dimer repeat and fit the bit layout")
    board = federation(2)
    _, source, _ = guide(board)
    route = source[: 2 * n + 2]
    if len(route) != 2 * n + 2 or len(set(route)) != len(route):
        raise ValueError("The inherited physical prefix is incomplete or repeated")
    assert all(b in board.neighbours[a] for a, b in zip(route[:-1], route[1:], strict=True))
    degree = np.asarray(board.degree)[route[1:-1]]
    np.testing.assert_array_equal(degree, np.tile([6, 6, 5, 5], n // 2))
    return tuple(route), degree


def load_words(wall_words, width):
    """Return binary 0/2 load words with the inherited parked double on the left."""
    parity = wall_words.copy()
    shift = 1
    while shift < width:
        parity ^= parity << shift
        shift *= 2
    stagger = sum(1 << j for j in range(1, width, 2))
    return (parity ^ np.uint64(stagger)) & np.uint64((1 << width) - 1)


def fixed_stock(n, first, last):
    """Enumerate every admitted wall word within the stated count cutoff."""
    width = 2 * n
    sites = tuple(1 << j for j in range(width + 1))
    accepted = []
    for count in range(first, last + 1, 2):
        walls = np.fromiter(
            (sum(term) for term in combinations(sites, count)),
            dtype=np.uint64,
            count=comb(width + 1, count),
        )
        accepted.append(walls[np.bitwise_count(load_words(walls, width)) == n])
    return np.concatenate(accepted)


def build_sector(n, endpoint, wall_limit):
    """Use every native internal contact, including hops out of the retained space."""
    if endpoint not in (0, 2):
        raise ValueError("The right boundary is an empty or a double reference")
    first = endpoint // 2
    if not first <= wall_limit <= 2 * n + 1 or (wall_limit - first) % 2:
        raise ValueError("The cutoff must match the boundary wall-count parity")
    _, degree = geometry(n)
    width = 2 * n
    waves = fixed_stock(n, first, wall_limit)
    minimal = [1 << j for j in range(0, width + 1, 2)] if endpoint else [0]
    np.testing.assert_array_equal(waves[: len(minimal)], minimal)
    native = law.seam_term(8)
    unlike = law.SRC.index((0, 2))
    reversed_pair = law.SRC.index((2, 0))
    cost, hop = native[unlike, unlike], native[unlike, reversed_pair]
    assert (cost, hop) == (32.5, -0.5)
    private = sum(1 << j for j, d in enumerate(degree) if d == 5)
    loads = load_words(waves, width)
    potential = 32 * np.bitwise_count(loads & np.uint64(private)).astype(int)
    diagonal = potential + cost * (width + 1 - np.bitwise_count(waves))
    reference = float(diagonal[0])
    np.testing.assert_array_equal(diagonal[: len(minimal)], reference)

    order = waves.argsort()
    sorted_waves = waves[order]
    rows, columns, omitted, omitted_columns = [], [], [], []
    for j in range(width - 1):
        # The internal bond between unlike loads has no wall. Swapping its
        # endpoints toggles the two *neighbouring* equal-bond records.
        source = np.flatnonzero((waves & np.uint64(1 << (j + 1))) == 0)
        target = waves[source] ^ np.uint64((1 << j) | (1 << (j + 2)))
        known = np.bitwise_count(target) <= wall_limit
        known_target = target[known]
        indices = np.searchsorted(sorted_waves, known_target)
        np.testing.assert_array_equal(sorted_waves[indices], known_target)
        rows.append(order[indices].astype(np.int32))
        columns.append(source[known].astype(np.int32))
        omitted.append(target[~known])
        omitted_columns.append(source[~known].astype(np.int32))

    row = np.concatenate(rows)
    operator = csr_matrix(
        (np.full(len(row), hop), (row, np.concatenate(columns))),
        shape=(len(waves), len(waves)),
    )
    operator.setdiag(diagonal - reference)
    operator.eliminate_zeros()
    assert (operator - operator.T).nnz == 0
    outside_words, inverse = np.unique(np.concatenate(omitted), return_inverse=True)
    outside = csr_matrix(
        (np.full(len(inverse), hop), (inverse, np.concatenate(omitted_columns))),
        shape=(len(outside_words), len(waves)),
    )
    if len(outside_words):
        np.testing.assert_array_equal(np.bitwise_count(outside_words), wall_limit + 2)
        np.testing.assert_array_equal(np.bitwise_count(load_words(outside_words, width)), n)
    return WallSector(n, endpoint, wall_limit, reference, waves, operator, outside_words, outside)


def frame(sector, lines):
    """Return decreasing Ritz values in the centered native units."""
    operator = sector.operator
    rng = np.random.default_rng(4159 + 3 * sector.dimers + sector.endpoint)
    e, vec = eigsh(
        operator, k=lines, which="LA", tol=2e-13, v0=rng.standard_normal(operator.shape[0])
    )
    e, vec = e[::-1], vec[:, ::-1]
    assert np.linalg.norm(operator @ vec - vec * e, ord="fro") < 2e-8
    return e, vec


def check_native_blocks():
    """Compare retained and crossing entries with full native words on a short prefix."""
    n = 4
    words, addresses, bits = measure.physical_basis(n)
    _, degree = geometry(n)
    for endpoint, cap in ((0, 4), (2, 5)):
        sector = build_sector(n, endpoint, cap)
        bare, _, _ = measure.matrix(words, addresses, bits, degree, 0, endpoint)
        mapped = [addresses[int(w)] for w in load_words(sector.walls, 2 * n)]
        outside = [addresses[int(w)] for w in load_words(sector.outside_walls, 2 * n)]
        actual = sector.operator.toarray() + np.eye(len(mapped)) * sector.diagonal_reference
        np.testing.assert_array_equal(actual, bare[mapped][:, mapped].toarray())
        np.testing.assert_array_equal(sector.outside.toarray(), bare[outside][:, mapped].toarray())
        omitted = sorted(set(range(len(words))) - set(mapped) - set(outside))
        assert bare[omitted][:, mapped].nnz == 0


if __name__ == "__main__":
    check_native_blocks()
    print("Retained and crossing entries equal the full native operator on both reference arms.")
