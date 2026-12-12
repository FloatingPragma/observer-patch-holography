"""Coherent return of a proposed filled band and a one-colour release.

All site, bond and lower-rank indices in this file start at zero.
"""

import argparse
from fractions import Fraction
from itertools import combinations
from math import factorial

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from ....electric import CHARGE_THIRDS, swap_term
from . import alternating_source as source
from . import medium_bounds, terminals


def require(ok, message):
    if not ok:
        raise ValueError(message)


def filled(m, gain):
    """Dirichlet orbitals, sorted occupied positions and normalized determinants."""
    require(m in (8, 12, 16) and gain in (.5, 1), "unknown arm")
    n = m//2
    one = np.diag(gain + (-1.)**np.arange(m)/24)
    one -= gain/2 * (np.eye(m, k=1) + np.eye(m, k=-1))
    e, modes = np.linalg.eigh(one)
    radius = np.hypot(1/24, gain*np.cos(np.pi*np.arange(1, n+1)/(m+1)))
    np.testing.assert_allclose(e, gain + np.r_[-radius, radius[::-1]], atol=1e-14)
    sites = np.array(list(combinations(range(m), n)))
    state = np.linalg.det(modes[sites, :n])
    require(state.min()*state.max() > 0 and abs(state @ state-1) < 1e-11, "bad filling")
    return sites, state, sum(e[:n])


def release_lowers(m, indices):
    """Keep the U,L strict outcome and exchange selected branch lowers onto the path."""
    path, branches = source.source(m)
    _, base, _ = source.verify(path, branches)
    require(base == tuple(1+j % 2 for j in range(m-1)), "changed stagger")
    require(path[0] == 2661 and branches[0] == (2669,), "changed support")
    edges = source.links(path, branches)
    word = source.preparation(path, branches)
    word[path[0]], word[path[1]] = source.U, source.L
    current = source.field(edges, word)
    for i in indices:
        x, y = path[i], branches[i][0]
        t = swap_term(word[x], word[y], current[x, y])
        require((t.left, t.right) == (source.L, source.U), "missing parked lower")
        word[x], word[y], current[x, y] = t.left, t.right, t.flux
        require(current == source.field(edges, word), "wrong transferred field")
    return np.array([sum(CHARGE_THIRDS[word[x]] for x in b) for b in branches])


def supports(m, matched):
    if matched:
        return release_lowers(m, range(2, m, 2))
    path, _, edges, colours, _ = terminals.arrangement(m)
    require(path[0] == 10 and (10, 57) in edges and colours[3] == 57, "changed terminal")
    return 1+np.arange(m) % 2


def diagonals(m, sites, gain, charges):
    """Free and residual diagonals in units of 1/72, plus the actual cut readings."""
    n = sites.shape[1]
    j = np.arange(m-1)
    b = 1 + j % 2
    base = np.cumsum(charges)[:-1]
    occupied = np.zeros((len(sites), m), dtype=np.int64)
    np.put_along_axis(occupied, sites, 1, axis=1)
    k = np.cumsum(occupied, axis=1)[:, :-1]
    g = int(2*gain)
    free = 36*n*g + 3*np.sum((-1)**sites, axis=1)
    correction = 3*n + np.sum(2*base**2 - 12*(base-b)*k + 18*k*(k-1), axis=1)
    correction -= 36*g*np.sum(np.diff(sites, axis=1) == 1, axis=1)
    correction -= 18*g*(occupied[:, 0] + occupied[:, -1])
    return free, correction, base-3*k


def released(m, gain, field, matched):
    """Read the exact integer diagonal and the allowed exchanges from the arm."""
    diag, rate, neighbours = medium_bounds._matrix(m, 0, gain, 0)
    ptr = np.cumsum([0]+[len(row) for row in neighbours])
    # The original terminal arm has one additional positive third on odd cuts.
    original = field.copy()
    original[:, 1::2] += int(matched)
    np.testing.assert_array_equal(diag, rate*np.diff(ptr) + 100*np.sum(original**2, axis=1))
    diag = rate*np.diff(ptr) + 100*np.sum(field**2, axis=1)
    dest = [i for row in neighbours for i in row]
    hops = sparse.csr_matrix((np.full(len(dest), -rate), dest, ptr), shape=(len(diag),)*2)
    return (sparse.diags(diag, dtype=float) + hops)/medium_bounds.UNIT, np.array(diag)


def comparison(m, gain, matched=True):
    sites, state, energy = filled(m, gain)
    charges = supports(m, matched)
    free, correction, field = diagonals(m, sites, gain, charges)
    h, diagonal = released(m, gain, field, matched)
    np.testing.assert_array_equal(72*diagonal, medium_bounds.UNIT*(free+correction))
    # Remove only the calculated residual, keeping all the exchange edges.
    control = h - sparse.diags(correction/72)
    require(np.linalg.norm(control @ state - energy*state) < 1e-11, "free control")
    image = h @ state
    spread = np.linalg.norm(image-(state @ image)*state)
    score = abs(state @ expm_multiply(-1j*h, state))**2  # Three local records.
    require(spread > .1 and score < .99, "no resolved dephasing")
    return spread, score


def same_side(matrix, initial, same):
    """Five calibrated units, integer 72 H, complex Taylor numerator in two parts."""
    h = np.asarray(matrix, dtype=object)
    require(h.tolist() == h.T.tolist(), "non-Hermitian contact")
    degree = 112
    scale = 5*max(abs(h).sum(axis=1))
    tail = Fraction(scale, 72)**(degree+1)/factorial(degree+1)
    require((2+tail)*tail < Fraction(1, 10**12), "insufficient Taylor degree")
    term = np.eye(len(h), dtype=int)[initial].astype(object)
    real, imag = term.copy(), 0*term
    for k in range(1, degree+1):
        term = 5*(h @ term)
        real *= 72*k
        imag *= 72*k
        if k % 2:
            imag += (-1)**((k+1)//2)*term
        else:
            real += (-1)**(k//2)*term
    return Fraction(sum((real**2+imag**2)[same]), (72**degree*factorial(degree))**2)


def collision(gain):
    """Two adjacent lowers straddling cut 3. Count arrivals on one side."""
    pairs = list(combinations(range(8), 2))
    sites = np.array(pairs)
    free, correction, field = diagonals(8, sites, gain, release_lowers(8, [4]))
    same = field[:, 3] != -1
    np.testing.assert_array_equal(same, (sites[:, 1] < 4) | (sites[:, 0] >= 4))
    initial = pairs.index((3, 4))
    h = np.diag(free+correction)
    for i, (x, y) in enumerate(pairs):
        for p in ((x-1, y), (x+1, y), (x, y-1), (x, y+1)):
            if p in pairs:
                h[i, pairs.index(p)] = -int(36*gain)
    touch = (sites[:, 1] == sites[:, 0]+1)
    ends = (sites[:, 0] == 0).astype(int) + (sites[:, 1] == 7)
    add_contact = h + np.diag(int(72*gain)*touch)
    independent = h - np.diag(correction+int(36*gain)*ends)
    return tuple(same_side(op, initial, same) for op in (h, add_contact, independent))


def mobile_bound(gain):
    """Every input with the first colour parked, after one record."""
    require(gain in (.5, 1), "unknown gain")
    j = Fraction(gain)
    g = j/2
    x = g/3
    amplitude = x - x**3/6 - g*(j+Fraction(1, 4))/18
    require(amplitude > 0, "bound vacuous")
    return amplitude**2


def report():
    for gain in (1, .5):
        print("Same-side after contact, cancelled attraction and free", list(map(float, collision(gain))))
        for m in (8, 12, 16):
            for matched in (True, False):
                spread, score = comparison(m, gain, matched)
                print("Sites", m, "gain", gain, "matched", matched,
                      "spread", spread, "three-record return", score)
        print("One-record colour departure at least", float(mobile_bound(gain)))


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    report()
