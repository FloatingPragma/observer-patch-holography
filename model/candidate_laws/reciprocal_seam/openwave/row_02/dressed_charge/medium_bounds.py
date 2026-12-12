"""Integer enclosures of the alternating weak arm and a two-cut density witness."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from operator import index

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

UNIT = 3600
TICKS = 10**12


def block_count(inner, outer):
    """Count lowers at sites 4 through 7 from distal-to-centre cut fluxes in thirds."""
    value, remainder = divmod(6 - index(inner) + index(outer), 3)
    if remainder or not 0 <= value <= 4:
        raise ValueError("Cut readings incompatible with four weak singles")
    return value


def _matrix(m, sign, gain, probe, collector=0):
    """Integer 3600 H + probe B on words ordered by the positions of their lowers."""
    m, sign, probe = index(m), index(sign), index(probe)
    if m not in (8, 12, 16) or sign not in (-1, 0, 1) or probe not in (-1, 0, 1):
        raise ValueError("Unknown arm, sector or perturbation")
    if gain not in (1, .5):
        raise ValueError("Unknown exchange gain")
    rate = 1800 if gain == 1 else 900
    words = [sum(1 << j for j in positions) for positions in combinations(range(m), m//2+sign)]
    rank = {w: i for i, w in enumerate(words)}
    diag, adjacency = [], []
    for w in words:
        # A lower on the far supplier belongs to every internal distal cut.
        field, cost = -3*collector, 0
        neighbours = []
        # Close the cut just before each site, stopping before the centre stem.
        for j in range(m-1, 0, -1):
            field += 1 + j % 2 - 3*((w >> j) & 1)
            cost += 100*field*field
            if ((w >> j) ^ (w >> (j-1))) & 1:
                neighbours.append(rank[w ^ (3 << (j-1))])
        diag.append(cost + rate*len(neighbours) + probe*((w >> 3) & 15).bit_count())
        adjacency.append(neighbours)
    return diag, rate, adjacency


def _trial(diag, rate, adjacency):
    """Propose an integer test vector. No error estimate uses the Ritz values."""
    ptr = np.cumsum([0]+[len(row) for row in adjacency])
    cols = [i for row in adjacency for i in row]
    moves = sparse.csr_matrix((np.full(len(cols), rate, float), cols, ptr),
                              shape=(len(diag), len(diag)))
    h = sparse.diags(diag, dtype=float)-moves
    energies, vectors = eigsh(h, k=1, which="SA", v0=np.ones(len(diag)), tol=1e-13)
    # Large integers retain the tails of the 16-site proposal.
    return [int(abs(a)*2**256)+1 for a in vectors[:, 0]], round(energies.item()*2**48)


@lru_cache(maxsize=64)
def _enclose(m, sign, gain, probe, collector=0):
    """Bracket the bottom eigenvalue between the extremal component ratios."""
    diag, rate, adjacency = _matrix(m, sign, gain, probe, collector)
    x, shift = _trial(diag, rate, adjacency)
    den = [(d << 48)-shift for d in diag]
    if min(den) <= 0:
        raise ValueError("Unusable relaxation shift")
    # Adjacent transpositions connect the sector. The lowest eigenvector is
    # positive since a scalar minus the matrix is irreducible and nonnegative
    # for a large enough scalar. Multiplying Mx by that eigenvector proves both
    # inequalities for any positive x. Floors and the extra tick round outwards.
    for _ in range(100):
        if min(x) <= 0:
            raise ValueError("Lost strict positivity")
        hops = [rate*sum(x[j] for j in row) for row in adjacency]
        floor = [(d*a-b)*TICKS//(UNIT*a) for d, a, b in zip(diag, x, hops, strict=True)]
        lo, hi = min(floor), max(floor)+1
        if hi-lo <= 20:
            return Fraction(lo, TICKS), Fraction(hi, TICKS)
        # Damped Jacobi only improves the proposal. Termination requires a
        # complete fresh integer check on every word.
        x = [(a+7*((b << 48)//d))//8 for a, b, d in zip(x, hops, den, strict=True)]
    raise ValueError("Insufficient ground energy resolution")


def bounds(m, sign, gain):
    """Internal energy at m/2 + sign lowers, omitting stem and colour tail costs."""
    return _enclose(m, sign, gain, 0, 0)


def endpoint_bounds(m, d, t, gain):
    """Alternating arm plus both stems, omitting fixed colour fields.

    The near supplier has charge 3(1-d) and the far one has charge -3t.
    Endpoint material terms are parked. Only internal exchange and electric
    terms enter, with no added contrast penalty for a vacant stock.
    """
    d, t = index(d), index(t)
    if d not in (0, 1) or t not in (0, 1):
        raise ValueError("Endpoint lower occupations must be binary")
    lo, hi = _enclose(m, 1-d-t, gain, 0, t)
    stems = Fraction((1-d)**2+t**2, 4)
    return lo+stems, hi+stems


def interaction_bounds(m, gain):
    """Mixed difference with independent certificates on both single switches."""
    a, b = endpoint_bounds(m, 1, 0, gain)
    c, d = endpoint_bounds(m, 0, 1, gain)
    e, f = endpoint_bounds(m, 0, 0, gain)
    g, h = endpoint_bounds(m, 1, 1, gain)
    return a+c-f-h, b+d-e-g


def mean_block_count(sign):
    """Variational bounds on B without measuring a numerical eigenvector."""
    base = bounds(12, sign, 1)
    # E(d) = min <H + d B/3600>. The unperturbed ground is a trial
    # vector at d = +1 and -1, giving lower and upper bounds on its B.
    lo = UNIT*(_enclose(12, sign, 1, 1)[0]-base[1])
    hi = UNIT*(base[1]-_enclose(12, sign, 1, -1)[0])
    return lo, hi


def polarization_bounds():
    """Change in the four-site lower count on adding one lower at unit gain."""
    a, b = mean_block_count(1)
    c, d = mean_block_count(0)
    return a-d, b-c


if __name__ == "__main__":
    for length in (8, 12, 16):
        for strength in (1, .5):
            for change in (-1, 0, 1):
                print(length, strength, change, bounds(length, change, strength))
            print(length, strength, "interaction", interaction_bounds(length, strength))
    print("B(7) - B(6)", polarization_bounds())
