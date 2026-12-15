"""Exact rank over F_101 and a hidden four-holder switch on the nine singlets."""

from itertools import combinations

import numpy as np

from . import nested_screen as n


def rank101(rows):
    """A nonzero minor survives reduction of Gaussian integers with i -> 10."""
    pivots = []
    for row in rows:
        vec = row.ravel() % 101
        for pivot, base in pivots:
            vec = (vec - vec[pivot] * base) % 101
        nonzero = np.flatnonzero(vec)
        if nonzero.size:
            pivot = nonzero[0]
            pivots.append((pivot, (vec * pow(int(vec[pivot]), -1, 101)) % 101))
    return len(pivots)


def test_only_constants_survive_on_every_singlet_input():
    p = n.swap
    for i in n.LABELS:
        assert not np.any(sum(p(i + j) for j in n.LABELS if i != j))
    pairs = [p(i + j) for i, j in combinations(n.LABELS, 2)]
    even, odd = [], []
    for i, j, k in combinations(n.LABELS, 3):
        x, y = p(i + j), p(j + k)
        even.append(x @ y + y @ x)
        odd.append(x @ y - y @ x)
    a, b = n.sweep()
    f = (a + 10 * b) % 101
    for terms, expected in (
        (pairs, 27),
        (even, 48),
        (odd, 56),
        (pairs + even + odd, 131),
    ):
        assert rank101(h @ f - f @ h for h in terms) == expected
    # A separate nonconstant conserved reading exists at unrestricted support.
    assert not np.array_equal(f, f[0, 0] * n.EYE)


def switch(path, boundary):
    """Eight times Q = pullback of switch, represented by two integer arrays."""
    x, y = n.swap(path[:2]), n.swap(path[1:])
    c = 2 * n.EYE - x @ y - y @ x
    d = n.swap(boundary)
    return c + d @ c @ d, c @ d - d @ c


def test_hidden_inputs_at_the_two_boundaries():
    reverse = n.EYE, 0 * n.EYE
    for edge in reversed(n.VISITS):
        reverse = n.multiply((n.EYE, -n.swap(edge)), reverse)

    prices = [switch("HGI", "DG"), switch("FBA", "BC")]
    f = n.sweep()
    for j, (path, boundary) in enumerate((("HGI", "DG"), ("FBA", "BC"))):
        x, y = n.swap(path[:2]), n.swap(path[1:])
        w = 2 * n.EYE - x @ y - y @ x
        real, imag = prices[j]
        # W F = F Q since the remaining turns commute with this switch.
        a, b = n.multiply(f, (real, imag))
        assert np.array_equal(2 * w @ f[0], a)
        assert np.array_equal(2 * w @ f[1], b)
        assert real.trace() == 8 * 24 and imag.trace() == 0
        assert len(set(boundary + path)) == 4
        for pair in ("GA", "HB", "IC", "DF"):
            s = n.swap(pair)
            real, imag = real - s @ real @ s, imag - s @ imag @ s
        assert not (real.trace() or imag.trace())
        # Both orientations of every triple. Includes all smaller marginals.
        for i, k, h in combinations(n.LABELS, 3):
            s, t = n.swap(i + k), n.swap(k + h)
            for op in (s, t, n.swap(i + h), s @ t, t @ s):
                assert (real @ op).trace() == (imag @ op).trace() == 0
        for k, q in enumerate(prices):
            u, v = n.multiply((real, imag), q)
            assert u.trace() == 64 * (5 if j == k else 0)
            assert v.trace() == 0
        # The all-equal effect after twirling is (3/10) times the
        # symmetric projector. Use the full sweep, without odd detectors.
        out = n.multiply(n.multiply(f, (real, imag)), reverse)
        total = x + y + x @ y @ x
        sym6 = n.EYE + total + x @ y + y @ x
        divisor = 8 * 16 * 16
        assert (out[0] @ total).trace() == (out[1] @ total).trace() == 0
        assert (out[0] @ sym6).trace() == -20 * divisor
        assert (out[1] @ sym6).trace() == 0
