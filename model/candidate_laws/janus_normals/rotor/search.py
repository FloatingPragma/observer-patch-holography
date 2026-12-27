"""Enumerate the two-plane extensions of a Janus Normals reply in Z[phi]."""

from functools import cache
from itertools import product

import numpy as np

from .. import law

# Packed as [a,b] for a+b*phi. The native vectors are a tight frame of bound 4.
# Columns give (request dot normal) / A. No trigonometry enters the search.
PORTS = law.PORTS


def projections():
    table = np.zeros((2, 12, 15), dtype=np.int64)
    for carrier, sets in zip(table, (law.SMALL, law.LARGE), strict=True):
        for q, indices in enumerate(sets):
            carrier[q, indices] = np.array(law.SIGN[q])[indices]
    if not np.array_equal(table.sum(axis=0), law.SIGN):
        raise ValueError("Inconsistent normal signs")
    return table


def multiply(x, y, operation):
    a, b = x
    c, d = y
    t = operation(b, d)
    return np.array([operation(a, c)+t, operation(a, d)+operation(b, c)+t])


def verify_menu(table):
    # 5 times the Gram matrix. Every column is a signed normal in its image.
    gram = np.empty((2, 12, 12), dtype=np.int64)
    for p, q in product(PORTS, repeat=2):
        if p == q or law.network.opp[p] == q:
            gram[:, p, q] = (5 if p == q else -5), 0
        else:
            d = law.network.side(p, q)
            gram[:, p, q] = -d, 2*d
    assert np.array_equal(multiply(gram, gram, np.matmul), 20*gram)
    assert np.array_equal(multiply(gram, table, np.matmul), 20*table)
    assert np.all(multiply(table, table, np.multiply).sum(axis=1) == [[8], [4]])
    for i, (p, q) in enumerate(law.PAIRS):
        assert not table[:, [p, q], i].any()
    # With a fair answer on current ties, recover the original directional odds.
    numerators = table @ np.array(law.SIGN).T
    phi_squared = np.array([1, 1])[:, None, None]
    assert np.array_equal(numerators, multiply(gram, phi_squared, np.multiply))
    return numerators


@cache
def choices():
    return np.array(list(product((-1, 0, 1), repeat=9)), dtype=np.int64)


def exact(table, native, p, v):
    """Keep the original non-ties. Return all unit responses preserving p."""
    slots = [j for j in range(15) if not law.SIGN[p][j] or not law.SIGN[v][j]]
    if len(slots) != 9:
        raise ValueError("Need an oblique pair")
    signs = np.tile(law.SIGN[v], (len(choices()), 1))
    signs[:, slots] = choices()
    keep = (signs @ table[:, p].T == native[:, p, v]).all(axis=1)
    signs = signs[keep]
    # The denominator of every directional mean is 5*phi^2. The sum of
    # their squares must equal four. Largest intermediate < 12*3*15^2.
    means = table @ signs.T
    squares = multiply(means, means, np.multiply).sum(axis=1)
    keep = (squares == [[200], [300]]).all(axis=0)
    return {tuple(row): tuple(value) for row, value in
            zip(signs[keep], means[:, v, keep].T, strict=True)}


def sign(p, v, j, hand):
    """Change the sign on the union of the two tie planes only."""
    x = law.SIGN[v][j]
    if x and (law.SIGN[p][j] or j in law.LARGE[v]):
        return x
    turn = hand*law.TURN[v][p][j]
    return -turn if j in law.LARGE[p] else turn


def classify(p, v, table, native):
    viable = exact(table, native, p, v)
    forward, backward = (tuple(sign(p, v, j, hand) for j in range(15)) for hand in (1, -1))
    assert forward != backward
    assert viable.pop(forward) == viable.pop(backward) == (3, 5)
    assert len(viable) == 3 and set(viable.values()) == {(5, 5)}
    return forward, backward


def verify():
    table = projections()
    native = verify_menu(table)
    return sum(bool(classify(p, v, table, native)) for p, v in product(PORTS, repeat=2)
               if v not in (p, law.network.opp[p]))


def census():
    """Remove both tie restrictions. Stream all 3^15 tables in 3^6 batches."""
    table = projections().astype(np.int16)
    verify_menu(table)
    start = table[:, :, :9] @ choices().T.astype(np.int16)
    suffix = np.array(list(product((-1, 0, 1), repeat=6)), dtype=np.int16)
    rest = table[:, :, 9:] @ suffix.T
    states = set()
    count = 0
    for block in np.moveaxis(rest, 2, 0):
        a, b = start+block[:, :, None]
        good = ((a*a+b*b).sum(axis=0) == 200) & (((2*a+b)*b).sum(axis=0) == 300)
        count += int(good.sum())
        for i in np.flatnonzero(good):
            states.add(tuple(a[:, i])+tuple(b[:, i]))
    return count, len(states)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print("Verified oblique pairs:", verify())
    print("All unit tables and distinct responses:", census())
