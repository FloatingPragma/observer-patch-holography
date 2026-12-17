"""Sparse Collider columns and an exchange sign comparison with fixed local phases."""

from functools import lru_cache

import numpy as np
from scipy.sparse import csr_matrix, diags, eye

from .. import guides
from . import junction

# Exploratory choices. The two charge seats come first, followed by the two vacancies.
STOPS = {2: (17, (4, 6, 3, 5)), 3: (30, (4, 9, 5, 8))}


def gates(sector, label=None):
    """Multiply commuting disjoint columns. A sign on a hop counts intervening copies."""
    table = guides.columns()
    fields = np.array(sector.fluxes)
    words = np.array(sector.words)
    indexes = np.arange(len(words))
    for active in sector.layers:
        u = eye(len(indexes), format="csr", dtype=complex)
        idle = np.ones(len(indexes), complex)
        for e, (i, j) in enumerate(sector.edges):
            if e not in active:
                idle *= np.array([table[f, 4, 4][0] for f in fields[:, e]])
                continue
            stay, hop = np.array([table[f, a, b] for f, a, b in
                                  zip(fields[:, e], words[:, i], words[:, j], strict=True)]).T
            assert np.all(hop[words[:, i] == words[:, j]] == 0)
            if label is not None:
                # Equal labels do not jump. Only the order of the two like marks matters.
                moves = (words[:, i] == label) ^ (words[:, j] == label)
                crosses = np.any(words[:, min(i, j)+1:max(i, j)] == label, axis=1)
                hop[moves & crosses] *= -1
            step = csr_matrix((np.r_[stay, hop],
                               (np.r_[indexes, sector.swaps[e]], np.tile(indexes, 2))),
                              shape=u.shape)
            step.eliminate_zeros()
            u = step @ u
        yield diags(idle) @ u


def evolve(sector, operators, count, keep, *, copied=False):
    """Report unconditioned weights. A no leaves the run only at a complete matching."""
    if copied:
        operators = tuple(abs(u).power(2) for u in operators)
    v = sector.launch().real if copied else sector.launch()
    for t in range(count):
        v = operators[t % len(operators)] @ v
        v[~keep] = 0
        yield v


def terminal(sector, k):
    key = STOPS[k][1]
    return next(i for i, w in enumerate(sector.words)
                if junction.at(w, 5)+junction.at(w, 0) == key)


def counter(sector, operators, transitions, count):
    """Keep only the parity of partner transport in an additional coherent bit."""
    split = []
    for u, arcs in zip(operators, transitions, strict=True):
        steps = []
        for flag in (0, 1):
            hops = [(x, y) for x, y, f in arcs if f == flag]
            if not hops:
                steps.append(csr_matrix(u.shape, dtype=complex))
                continue
            i, j = zip(*hops)
            # A matching has at most one effective subset for each ordered pair of words.
            entries = np.asarray(u[list(j), list(i)]).ravel()
            steps.append(csr_matrix((entries, (j, i)), shape=u.shape))
        split.append(steps)
    even = sector.launch()
    odd = np.zeros_like(even)
    for t in range(count):
        a, b = split[t % len(split)]
        even, odd = a @ even + b @ odd, b @ even + a @ odd
    return even, odd


def unguarded(s, k, operators, keep):
    """Sharp readout only at the terminal count. Return hit and pairable probabilities."""
    free = np.ones_like(keep)
    weights = abs(list(evolve(s, operators, STOPS[k][0], free))[-1])**2
    assert abs(weights.sum()-1) < 1e-11
    return float(weights[terminal(s, k)]), float(weights[keep].sum())


@lru_cache(maxsize=4)
def comparison(k, deposited):
    s = junction.selection(k).sector(deposited)
    stop, _ = STOPS[k]
    index = terminal(s, k)
    pairs = list(junction.pairing(s, k))
    assert pairs[0] and pairs[index]
    keep = np.array(list(map(bool, pairs)))
    transitions = list(junction.transport(s, pairs))
    first = junction.first_overlap(transitions)
    native = tuple(gates(s))
    opposite = tuple(gates(s, 5))
    a = np.array(list(evolve(s, native, stop, keep)))
    b = np.array(list(evolve(s, opposite, stop, keep)))
    even, odd = counter(s, native, transitions, stop)
    np.testing.assert_allclose(even+odd, a[-1], rtol=0, atol=1e-13)
    np.testing.assert_allclose(even-odd, b[-1], rtol=0, atol=1e-13)
    variants = dict(release=abs(a[-1])**2, reversed=abs(b[-1])**2,
                    parity=abs(even)**2+abs(odd)**2,
                    copied=list(evolve(s, native, stop, keep, copied=True))[-1])
    diff = np.abs(abs(a)**2-abs(b)**2)
    assert np.flatnonzero(diff.max(axis=1) > 1e-14)[0]+1 == first
    rates = {name: (float(row[index]), float(row.sum())) for name, row in variants.items()}
    rates["free"] = (unguarded(s, k, native, keep)[0], 1.)
    return rates


if __name__ == "__main__":
    for length in STOPS:
        for field in (True, False):
            sector = junction.selection(length).sector(field)
            yes = np.array(list(map(bool, junction.pairing(sector, length))))
            print(length, field, comparison(length, field))
            for name in (None, 5, 0):
                print("Free", name, unguarded(sector, length, tuple(gates(sector, name)), yes))
