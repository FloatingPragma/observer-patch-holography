"""Terminal colour tests at the B origin of the six-holder guide.

The input is I/729 − t J/6. J reflects marker positions and vanishes on
the other 723 words. A marker means exactly one colour 2 among five 1s.
Every holder reports its terminal colour. Every trial counts.

For the short test, apply three +π/6 pulses to colour 2 at address 2,
then one B visit (01, 23, 45). Keep detector labels only for marker
words at 2 and 3. They give 1/729 − t/6 and 1/729 + t/6 respectively.

For the complete test first swap 12, then 01/23/45, then 12/34.
Each of these parallel rounds uses two half turns on each named link,
with other links held. Three rounds are shortest among disjoint
nearest-neighbour swap rounds. The order is now 2,3,0,5,1,4.
Give colour 2 at 0,2,4 the same three pulses in parallel and run B.
The even and odd marker positions read the +1 and −1 eigenspaces of J.
The remaining words read its kernel. Thus the test resolves a common
eigenbasis for the family. The routing, timing and aligned pulses are
supplied terminal operations, separate from the preceding free release.
"""

from itertools import combinations

import numpy as np

from . import six_radii as s

MARKERS = 3 ** np.arange(5, -1, -1)
B = (0, 2, 4)
ROUTE = ((1,), B, (1, 3))
ORDER = (2, 3, 0, 5, 1, 4)


def shift(word, layer):
    sites = list(word)
    for j in layer:
        sites[j], sites[j + 1] = sites[j + 1], sites[j]
    return tuple(sites)


def test_shortest_parallel_route():
    rounds = [
        a
        for n in range(4)
        for a in combinations(range(5), n)
        if all(i + 1 < j for i, j in zip(a, a[1:]))
    ]
    word = tuple(range(6))
    reached = {word}
    for layer in ROUTE:
        assert layer in rounds
        assert not any(all(w[j] + w[j + 1] == 5 for j in B) for w in reached)
        reached = {shift(w, a) for w in reached for a in rounds}
        word = shift(word, layer)
    assert word == ORDER and all(word[j] + word[j + 1] == 5 for j in B)


def circuit(route, sites):
    """All 729 input columns, omitting a common electric phase."""

    def visit(u, links):
        for j in links:
            u = (u + 1j * u[s.SWAP[j]]) / (1 + 1j)
        return u

    u = np.eye(729, dtype=complex)
    for layer in route:
        u = visit(visit(u, layer), layer)
    for _ in range(3):
        for j in sites:
            u[s.ROWS[j][1]] *= np.exp(1j * np.pi / 6)
    return visit(u, B)


def check(u, signs):
    """Full outcome law and individual effects, including the null branch."""
    marker = u[:, MARKERS]
    target = np.zeros(729)
    target[MARKERS] = signs
    blank = np.sum(abs(u) ** 2, axis=1) / 729
    tangent = -np.sum(marker[:, ::-1] * marker.conj(), axis=1).real / 6
    np.testing.assert_allclose(blank, 1 / 729, atol=1e-16, rtol=0)
    np.testing.assert_allclose(tangent, -target / 6, atol=1e-15, rtol=0)
    for t in (0, 1 / 128, -1 / 128, 6 / 729, -6 / 729):
        law = blank + t * tangent
        assert min(law) >= -1e-16 and abs(sum(law) - 1) < 1e-13
        np.testing.assert_allclose(law, 1 / 729 - target * t / 6, atol=1e-16, rtol=0)
    # These rows test arbitrary coherent inputs, including non-marker terms.
    for j, sign in enumerate(signs):
        if sign:
            v = u[MARKERS[j]]
            k = ORDER[j] if all(signs) else j
            wanted = np.zeros(729)
            wanted[MARKERS[k]] = 1
            wanted[MARKERS[5 - k]] = sign
            np.testing.assert_allclose(v, v[MARKERS[k]] * wanted, atol=1e-15, rtol=0)
            assert abs(abs(v[MARKERS[k]]) ** 2 - 0.5) < 1e-15


def test_short_and_null():
    check(circuit((), (2,)), (0, 0, 1, -1, 0, 0))
    for sites in ((), range(6)):
        check(circuit((), sites), (0,) * 6)


def test_common_eigenbasis():
    u = circuit(ROUTE, B)
    check(u, (1, -1) * 3)
    # U J U† diagonal on every output, including all zero eigenvalues.
    marker = u[:, MARKERS]
    eigenvalues = np.zeros(729)
    eigenvalues[MARKERS] = (1, -1) * 3
    np.testing.assert_allclose(
        marker[:, ::-1] @ marker.conj().T, np.diag(eigenvalues), atol=1e-15, rtol=0
    )


def test_unpaused_quarter_phase_obstruction():
    """No prefix of B,A,B,A,… sorts all three signs with quarter phases.

    Use only whole alternating layers and diagonal marker phases from
    {1,−1,i,−i} independently at each address before, between or after
    layers. Discard common phases. A sharp J reading by terminal colour
    words requires U J = D U on the six marker inputs, with D diagonal
    in ±1. Indeed every terminal marker row must be a J eigenvector.

    Multiply each layer by 1+i. The entries are now Gaussian integers.
    Reduce modulo 1+i by sending a+bi to a+b modulo two. Every allowed
    phase and both signs become one. Hence every row of the scaled
    product must equal its reversal. A pair replaces both rows by
    their sum, and a wait produces a zero row.

    The empty prefix and B alone each have a non-palindromic row.
    After B then A the rows are (0,u,u,v,v,0), with u=111100 and
    v=001111. B gives (u,u,u+v,u+v,v,v), then A interchanges u,v
    in the first pattern. This induction covers every truncation.
    Neither u nor v equals its reversal. The contradiction excludes
    exact sorting only. Individual π/6 increments between visits,
    general analyzers and schedules with extra holds are outside it.
    """

    def reduce(z):
        assert np.array_equal(z, np.rint(z))
        return (z.real + z.imag).astype(int) % 2

    assert reduce(np.array([1, -1, 1j, -1j])).tolist() == [1] * 4
    b, a = (reduce((1 + 1j) * layer) for layer in (s.B, s.A))
    assert not np.array_equal(s.EYE, s.EYE[:, ::-1])
    assert not np.array_equal(b, b[:, ::-1])
    u, v = np.array([[1, 1, 1, 1, 0, 0], [0, 0, 1, 1, 1, 1]])
    zero = np.zeros_like(u)
    rows = a @ b % 2
    for left, right in [(u, v), (v, u)]:
        assert np.array_equal(rows, [zero, left, left, right, right, zero])
        assert not np.array_equal(rows, rows[:, ::-1])
        rows = b @ rows % 2
        cross = (left + right) % 2
        assert np.array_equal(rows, [left, left, cross, cross, right, right])
        assert not np.array_equal(rows, rows[:, ::-1])
        rows = a @ rows % 2
    assert np.array_equal(rows, a @ b % 2)
