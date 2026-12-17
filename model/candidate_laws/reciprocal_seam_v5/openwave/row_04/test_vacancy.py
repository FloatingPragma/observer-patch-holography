"""Sharp appointments, silent alternatives, registered periods and uniform bounds."""

from fractions import Fraction as F
from itertools import pairwise, product
from math import hypot, pi, sin

import numpy as np
import pytest

from . import vacancy as v


def test_archived_records():
    assert v.sha256(v.DATA.read_bytes()).hexdigest() == (
        "6135d6c059e6f8d3c22cc3740ad135ceb3688623e8e8e8457f477c83c399cb69"
    )
    homes, edges = v.read()
    assert (len(homes), len(edges)) == (15, 14)
    assert bytes.fromhex(homes[v.C][3])[22:24] == bytes((1, 1))
    assert homes[v.C][2][1] == v.L
    visits = {k: bytes.fromhex(r[4]) for k, r in homes.items()}
    z = {k: b[0] for k, b in visits.items()}
    assert [z[h] for h in v.LINE] == [4, 4, 0]
    for h in v.LINE + v.WALLS:
        r = bytes.fromhex(homes[h][3])
        current = np.frombuffer(bytes.fromhex(homes[h][5]), "i1")
        for i, priority in enumerate(v.panel.ranks(r)):
            assert (priority == 0) == (r[4 + i] >> 4 == 3) == (current[i] == -128)
    for d, a, b in edges:
        outs, fluxes = [], []
        for x, y in ((a, b), (b, a)):
            slot = homes[x][2].index(y)
            row = bytes.fromhex(homes[x][3])
            assert (d, y) in v.order(homes[x])
            assert visits[x][slot + 2] == z[x]
            assert (
                row[4 + slot] & 15
                == v.dynamics.LOADS[z[x]] + 4 * v.dynamics.LOADS[z[y]]
            )
            outs.append(visits[x][slot + 5])
            fluxes.append(int(np.frombuffer(bytes.fromhex(homes[x][5]), "i1")[slot]))
        assert fluxes[0] == -fluxes[1]
        assert any(
            [term.left, term.right] == outs and term.flux == fluxes[0]
            for term in v.dynamics.write(z[a], z[b])
        )
        z[a], z[b] = outs
    assert (
        [z[h] for h in v.LINE + v.WALLS]
        == [visits[h][1] for h in v.LINE + v.WALLS]
        == [4, 4, 0, 6, 6]
    )


def test_one_link_distinguishes_every_other_sharp_charge_pair():
    def p(j):
        w = hypot(pi / 4, j * j / 216)
        return (pi / 4 * sin(w) / w) ** 2 if j else 0

    for x, y in product(range(1, 6), repeat=2):
        q, r = v.dynamics.Q[x], v.dynamics.Q[y]
        all_trials = v.launches(x, y)
        live = {
            (word, links): m
            for (walls, word, links), m in all_trials.items()
            if walls == (6, 6)
        }
        assert live == {((x, y, 0), (0, 0)): F(3, 256), ((x, 0, y), (0, -r)): F(3, 256)}
        hit = 0
        for word, links in live:
            s = v.sector(word, links)
            hit += (
                sum(
                    abs(z) ** 2
                    for z, f in zip(s.evolve(1), s.fluxes, strict=True)
                    if f[0]
                )
                / 2
            )
        assert hit == pytest.approx((p(q) + p(r - q)) / 2, abs=2e-14, rel=0)
        assert hit == 0 if x == y == 4 else hit > 0.24984
    # Either wall alone admits the same internal readings on a larger component.
    stock = v.launches()
    for k in range(2):
        assert any(
            walls[k] == 6
            and walls[1 - k] != 6
            and word == (4, 4, 0)
            and links == (0, 0)
            for walls, word, links in stock
        )


# Twice the vacancy propagator in L,C,R order.
V2 = np.array([[1 - 1j, 1 + 1j, 0], [1, -1j, 1 + 1j], [1j, 1, 1 - 1j]])
LOCAL = {
    0: 0,
    2: F(5, 16),
    4: F(85, 256),
    6: F(1341, 4096),
    8: F(21797, 65536),
    10: F(347725, 1048576),
}


def test_native_free_and_unread():
    block = np.zeros((3, 3), complex)
    for j, word in enumerate(((0, 4, 4), (4, 0, 4), (4, 4, 0))):
        s = v.sector(word, (0, 0))
        assert s.layers == ((0,), (1,)) and set(s.fluxes) == {(0, 0)}
        for w, u in zip(s.words, s.evolve(2), strict=True):
            block[v.LINE.index(s.owners[w.index(0)]), j] = u
    np.testing.assert_allclose(2 * block, V2, atol=2e-14, rtol=0)
    # Retain the two-site coherence when L is occupied.
    rho = np.diag([0, 0.5, 0.5])
    gaps = []
    for n in range(61):
        P = np.linalg.matrix_power(block, n)
        assert sum(abs(P[0, 1:]) ** 2) / 2 == pytest.approx(
            float(v.vacancy(n)), abs=5e-14, rel=0
        )
        if n % 2:
            assert v.vacancy(n) >= F(23, 108)
        else:
            gaps.append(abs(float(v.vacancy(n)) - rho[0, 0].real))
        rho = block @ rho @ block.conj().T
        rho[0, 1:] = rho[1:, 0] = 0
    assert all(max(a, b) > 0.1 for a, b in pairwise(gaps))


def test_uniform_tail_certificate():
    # Integer realification of the local unread measurement.
    a, b = V2.real.astype(np.int64), V2.imag.astype(np.int64)
    V = np.block([[a, -b], [b, a]])
    M = np.diag([0, 1, 1] * 2)
    keep = np.equal.outer(np.arange(6) % 3 == 0, np.arange(6) % 3 == 0)
    for n in range(1, 11):
        M = (V @ M @ V.T) * keep
        if not n % 2:
            assert F(int(M[0, 0]), 2 * 4**n) == LOCAL[n]
    gap = F(int(np.trace(M @ M)), 2 * (2 * 4**10) ** 2) - F(1, 3)
    assert gap == F(156891967, 1649267441664) < F(1, 100) ** 2
    for n in range(0, 10, 2):
        assert max(abs(v.vacancy(i) - LOCAL[i]) for i in (n, n + 2)) > F(1, 10)
    assert F(9, 4) * F(5, 8) ** 2 < F(63, 64)
    assert F(67, 336) < F(2, 9)
