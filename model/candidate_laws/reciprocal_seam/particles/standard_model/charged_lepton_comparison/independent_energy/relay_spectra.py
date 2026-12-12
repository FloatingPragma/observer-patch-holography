"""Exhaust the binary gains on all 21 endpoint pairs of the relay aperture."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations, product
import json

import numpy as np
import sympy as sp


PAIRS = list(combinations(range(7), 2))


def exact_integers(matrices):
    scale = int(sp.ilcm(*(sp.denom(a) for matrix in matrices for a in matrix)))
    arrays = np.array([(scale * x).tolist() for x in matrices], dtype=np.int64)
    for array, matrix in zip(arrays, matrices, strict=True):
        assert sp.Matrix(array) == scale * matrix
    assert np.max(np.abs(arrays)) <= 10**4
    return arrays


def lower_rank(matrices):
    """Each nonzero minor modulo 101 is a nonzero integer minor. Stop after three pivots."""
    a = (matrices % 101).copy()
    group = np.arange(len(a))
    rank = np.zeros(len(a), dtype=int)
    for _ in range(3):
        # Find any nonzero pivot in this independent block of each setting.
        nz = (a != 0).reshape(len(a), -1)
        keep = nz.any(axis=1)
        a, group, nz = a[keep], group[keep], nz[keep]
        rank[group] += 1
        i, j = np.divmod(nz.argmax(axis=1), a.shape[2])
        ix = np.arange(len(a))
        lead = a[ix, i, j]
        assert np.all(lead)
        a = (
            lead[:, None, None] * a - a[ix, i, :][:, None, :] * a[ix, :, j][:, :, None]
        ) % 101
    return rank


def permutations_of_arms():
    for a, b in product(permutations([1, 2, 3]), permutations([4, 5, 6])):
        yield (0,) + a + b
        yield (0,) + b + a


def orbit(edges):
    return {
        tuple(sorted(tuple(sorted([sigma[i], sigma[j]])) for i, j in edges))
        for sigma in permutations_of_arms()
    }


def signatures(edges):
    return tuple(str(i) + str(j) for i, j in edges)


def line_test(matrix):
    """Exactly three double roots mean that the monic polynomial is a square of a square-free cubic."""
    p = matrix.charpoly().as_poly()
    q = p.sqf_part()
    if q.degree() != 3 or p != q * q:
        return None
    m = -q.all_coeffs()[1] / 3
    assert all(q.eval(m + i) == 0 for i in (-1, 0, 1))
    return tuple(m + i for i in (-1, 0, 1))


def census(steady, odd):
    # The field is scalar on steady. Split H into the retained and rejected parts.
    inverse = (steady.T * steady).inv() * steady.T
    inside = [inverse * odd[e] * steady for e in PAIRS]
    lost = [
        odd[e] * steady - steady * block for e, block in zip(PAIRS, inside, strict=True)
    ]
    indices = [j for j, k in enumerate(lost) if k != sp.zeros(35, 8)]
    internal = sorted(set(range(21)) - set(indices))
    independent = sp.Matrix.hstack(*lost).T.rref()[1]
    assert len(indices) == 15 and len(independent) == 6
    g = exact_integers(inside)
    compressed_rejection = exact_integers([a[list(independent), :] for a in lost])
    inter_settings = np.array(list(product([0, 1], repeat=15)), dtype=np.int64)
    intra_settings = np.array(list(product([0, 1], repeat=6)), dtype=np.int64)
    inter_leaks = np.einsum(
        "ij,jkl->ikl", inter_settings, compressed_rejection[indices]
    )
    intra_blocks = np.einsum("ij,jkl->ikl", intra_settings, g[internal])
    # Independent full leakage coordinates, including rows omitted by the fast filter.
    raw = exact_integers(lost)
    rank = np.concatenate([lower_rank(batch) for batch in np.split(inter_leaks, 16)])
    # Exact checks for every survivor. A multiple of 101 cannot enter as a spurious zero.
    assert not np.any(rank == 1)
    for j in np.flatnonzero(rank < 3):
        full = np.einsum("j,jkl->kl", inter_settings[j], raw[indices])
        assert sp.Matrix(full).rank() == rank[j]

    low = np.flatnonzero(rank == 2)
    r = inter_leaks[low, None]
    inter_blocks = np.einsum("ij,jkl->ikl", inter_settings[low], g[indices])
    t = inter_blocks[:, None] + intra_blocks[None]
    assert np.max(np.abs(t)) <= 21 * 10**4 and np.max(np.abs(r)) <= 15 * 10**4
    two = np.concatenate([np.broadcast_to(r, t.shape[:2] + (6, 8)), r @ t], axis=2)
    repeated_rank = np.concatenate(
        [lower_rank(batch) for batch in np.split(two.reshape(-1, 12, 8), 16)]
    )
    repeated_rank = repeated_rank.reshape(len(low), 64)

    def selected(i, j):
        active = [k for k, val in zip(indices, inter_settings[i]) if val]
        active.extend(k for k, val in zip(internal, intra_settings[j]) if val)
        return tuple(PAIRS[k] for k in sorted(active))

    # If rank is two, any six-dimensional invariant space must coincide with this kernel.
    eligible = {selected(low[i], j) for i, j in zip(*np.where(repeated_rank <= 2))}
    six = len(eligible)
    doubles, signatures_checked, all_gaps = Counter(), [], set()
    three_double_orbits = []
    while eligible:
        e = min(eligible)
        family = orbit(e)
        assert family <= eligible
        eligible -= family
        h = sum((odd[x] for x in e), sp.zeros(35))
        k = inverse * h * steady
        leakage = h * steady - steady * k
        basis = sp.Matrix.hstack(*leakage.nullspace())
        assert basis.cols == 6
        v = steady * basis
        block = (v.T * v).inv() * v.T * h * v
        assert v * block == h * v
        triple = line_test(block)
        if triple:
            all_gaps.add(triple[1] - triple[0])
            doubles[triple[0]] += len(family)
            three_double_orbits.append(
                dict(pairs=e, lines=list(map(str, triple)), count=len(family))
            )
        signatures_checked.append(
            [signatures(e), len(family), list(map(str, block.charpoly().all_coeffs()))]
        )

    # When all eight survive, compare the complete weak spectrum with three equal-gap factors.
    retained = {selected(i, j) for i in np.flatnonzero(rank == 0) for j in range(64)}
    all_eight = len(retained)
    histogram = Counter()
    while retained:
        e = min(retained)
        family = orbit(e)
        assert family <= retained
        retained -= family
        h = sum((odd[x] for x in e), sp.zeros(35))
        k = inverse * h * steady
        assert steady * k == h * steady
        energies = k.eigenvals()
        levels = sorted(energies)
        assert all(a + 1 == b for a, b in zip(levels, levels[1:]))
        multiplicity = tuple(energies[x] for x in levels)
        expected = {1: (8,), 2: (4, 4), 3: (2, 4, 2), 4: (1, 3, 3, 1)}
        assert multiplicity == expected[len(levels)]
        histogram[multiplicity] += len(family)
        signatures_checked.append(
            [signatures(e), len(family), list(map(str, k.charpoly().all_coeffs()))]
        )

    assert (six, all_eight, sum(doubles.values())) == (3648, 512, 108)
    assert all_gaps == {1}
    return dict(
        hypothesis="Unit or zero gain on every individual pair, electric faces parked",
        total=2**21,
        inter_only=2**15,
        rejected_on_first_rank=int(np.count_nonzero(rank > 2)) * 64,
        rejected_on_second_rank=int(np.count_nonzero(repeated_rank > 2)),
        stationary_pure_directions={
            "under_six": 2**21 - six - all_eight,
            "six": six,
            "eight": all_eight,
        },
        six_with_three_double_lines=sum(doubles.values()),
        three_double_orbits=three_double_orbits,
        lowest_exchange_lines_and_counts={
            str(x): int(doubles[x]) for x in sorted(doubles)
        },
        common_step_of_each_double_triple="1",
        eight_multiplicities={
            " ".join(map(str, k)): int(histogram[k]) for k in sorted(histogram)
        },
        spectral_orbits=len(signatures_checked),
        spectrum_digest=sha256(json.dumps(signatures_checked).encode()).hexdigest(),
    )
