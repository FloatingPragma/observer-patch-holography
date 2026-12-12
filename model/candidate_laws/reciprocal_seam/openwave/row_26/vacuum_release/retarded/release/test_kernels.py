"""Independent finite tori for the neutral-pair geometry, c2 and c5 kernels."""

from fractions import Fraction
from itertools import product

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release import (
    mesh,
)

# Independent integer coordinates. Owner labels are three times their location.
RING = np.array([(1, 1), (-1, 2), (-2, 1), (-1, -1), (1, -2), (2, -1)])
FACES = np.array([(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)])
CENTRES = np.array([(5, 0), (2, 3), (-5, 2)])


def honeycomb(n):
    """Connect nearest physical owners on a torus, independently of atom()."""
    points = np.array(
        [(3 * i + k, 3 * j + k) for i, j in np.ndindex(n, n) for k in (1, 2)]
    )
    lookup = {tuple(x): i for i, x in enumerate(points)}

    def index(x):
        return lookup[tuple(x % (3 * n))]

    edges = [
        (i, index(x + d))
        for i, x in enumerate(points)
        for d in RING
        if tuple((x + d) % (3 * n)) in lookup
    ]
    u, v = zip(*edges)
    adjacency = coo_matrix((np.ones(len(u)), (u, v)), shape=(len(points),) * 2).tocsr()
    assert (adjacency != adjacency.T).nnz == 0
    assert np.all(adjacency.sum(0) == 3)
    return points, index, (3 * eye(len(points)) - adjacency).tocsc()


def test_owner_potential_and_missing_staggered_mode():
    n = 12
    E, _ = mesh.grid(n)
    points, index, L = honeycomb(n)
    sz = len(points)
    s = np.where(points[:, 0] % 3 == 1, 1, -1)
    np.testing.assert_array_equal(L @ s, 6 * s)
    for x in points - 3 * (n // 2):
        cell, side = mesh.atom(x)
        np.testing.assert_array_equal(3 * cell + side, x)
    for y in points[:2]:
        j = index(y)
        local = np.where(points < 3 * n // 2, points, points - 3 * n)
        col = np.array([mesh.potential(E, x, y) for x in local])
        spike = np.zeros(sz)
        spike[j] = 1
        # grid sets the entire k=0 block to zero. Along with the constant
        # this removes an eigenvector with eigenvalue 6, even on neutral words.
        np.testing.assert_allclose(
            L @ col, spike - (s == s[j]) / n**2, atol=3e-14, rtol=0
        )
        correction = s * s[j] / (6 * sz)
        np.testing.assert_allclose(
            L @ (col + correction), spike - 1 / sz, atol=3e-14, rtol=0
        )
        column = col + correction
        # A physical nearest-neighbour dipole has known effective resistance
        # by edge transitivity and sum of effective resistances = sz-1.
        for x in points:
            i = index(x)
            if L[i, j] == -1:
                assert abs(2 * (column[j] - column[i]) - (sz - 1) / (3 * n * n)) < 2e-14


def owner_detunings(n, side):
    """Solve for the actual endpoint and spectator charges of both signs."""
    points, index, L = honeycomb(n)
    size = len(points)
    s = np.where(points[:, 0] % 3 == 1, 1, -1)

    def word(terms):
        b = np.zeros(size)
        for x, q in terms:
            b[index(x)] += q
        assert b.sum() == 0
        return b

    src = []
    for i in range(6):
        x, y = RING[i - 1], RING[i]
        z = RING[(i + 1 if side == 1 else i - 2) % 6]
        for first, last in ((1, -3), (-3, 1)):
            src.append(word([(x, first), (y, last), (z, 1), (x + y - z, 1)]))
    probe = []
    for c in CENTRES:
        spectators = [(3 * c + RING[i] + 9 * FACES[i], 1) for i in (0, 2, 4)]
        for j in range(6):
            for k in ((j + 1) % 6, j - 1):
                probe.append(word([(3 * c + RING[k], -3)] + spectators))
    A, P = np.array(src), np.array(probe)
    # Ground one owner. The additive constant drops out on the neutral probe.
    phi = splu(L[1:, 1:]).solve(A[:, 1:].T)

    def compare(cross):
        cross = cross.reshape(6, 2, len(CENTRES), 6, 2) / 54
        # Take the two signed coefficients of the four branch energies.
        signs = np.array([-1, 1])
        return (
            np.stack(
                (
                    np.einsum("isrjt,s->rij", cross, signs),
                    np.einsum("isrjt,t->rij", cross, signs),
                ),
                axis=-1,
            )
            / 4
        )

    return compare(phi.T @ P[:, 1:].T), compare(np.outer(A @ s, P @ s) / (6 * size))


def test_detunings_and_extrapolation():
    n = 24
    raw2, _ = mesh.grid(2 * n)
    raw4, _ = mesh.grid(4 * n)
    E, *_ = mesh.grids(n)
    for side in (-1, 1):
        projected = []
        for size, raw in ((2 * n, raw2), (4 * n, raw4)):
            exact, missing = owner_detunings(size, side)
            result = mesh.detunings(raw, CENTRES, side)
            np.testing.assert_allclose(result + missing, exact, rtol=0, atol=3e-14)
            # The through-corner exchange is on a single sublattice.
            assert np.max(abs(missing[..., 0])) > 1e-7 and not missing[..., 1].any()
            projected.append(exact)
        # At fixed positions the missing term cancels analytically in the
        # extrapolation, independently of all other finite-volume errors.
        assert 4 * Fraction(1, 12 * (4 * n) ** 2) == Fraction(1, 12 * (2 * n) ** 2)
        np.testing.assert_allclose(
            mesh.detunings(E, CENTRES, side),
            (4 * projected[1] - projected[0]) / 3,
            rtol=0,
            atol=5e-14,
        )


def fourier(n, steps):
    """Full periodic character sum for both displacements and free rotation."""
    k = 2 * np.pi * np.array(list(np.ndindex(n, n)))[1:] / n
    ring = 1 - np.exp(1j * (k @ FACES.T))
    dual = ring + ring[:, [1, 2, 3, 4, 5, 0]]
    lam = np.sum(abs(ring[:, :3]) ** 2, axis=1)
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    w = 1 / (36 * lam * (3 * np.sin(theta)) * n * n)
    F1 = np.exp(-8 * w @ (abs(ring) ** 2))
    F2 = np.exp(-4.5 * w @ (abs(dual) ** 2))
    answer = []
    for tick in range(steps + 1):
        weight = w * np.cos(tick * theta)
        answer.append(
            [
                (ring.conj().T @ ((np.exp(1j * (k @ r)) * weight)[:, None] * dual)).real
                for r in CENTRES
            ]
        )
    return F1, F2, np.asarray(answer)


def c2_pilot(n, steps):
    """Evolve six actual electric seam impulses on oriented torus edges."""

    def face(p):
        return int(p[0] % n * n + p[1] % n)

    seams = [
        (face(np.array(x)), face(np.array(x) + v))
        for x in np.ndindex(n, n)
        for v in FACES[:3]
    ]
    rows = np.repeat(np.arange(len(seams)), 2)
    C = coo_matrix(
        (np.tile([1, -1], len(seams)), (rows, np.ravel(seams))),
        shape=(3 * n * n, n * n),
    ).tocsr()
    orientations = {(a, b): (i, 1) for i, (a, b) in enumerate(seams)}
    orientations.update({(b, a): (i, -1) for i, (a, b) in enumerate(seams)})

    def locate(p, i):
        return orientations[face(p), face(p + FACES[i % 6])]

    E = np.zeros((len(seams), 6))
    for i in range(6):
        k, z = locate(np.zeros(2, int), i)
        E[k, i] = z
    B = np.zeros((n * n, 6))
    out = np.zeros((steps + 1, len(CENTRES), 6, 6))
    for tick in range(steps):
        out[tick + 1] = out[tick]
        for r, j in product(range(len(CENTRES)), range(6)):
            for i in (j, j + 1):
                k, z = locate(CENTRES[r], i)
                out[tick + 1, r, :, j] += z * E[k] / 108
        B -= C.T @ E / 3
        E += C @ B / 3
    return out


def test_full_mode_covariance_and_integrated_electric_pilot():
    n, steps = 40, 9
    _, G = mesh.grid(n)
    F1, F2, (D, Y) = mesh.propagate(G, CENTRES, steps)
    a, b, direct = fourier(n, steps)
    np.testing.assert_allclose(a, F1, atol=3e-14, rtol=0)
    np.testing.assert_allclose(b, F2, atol=3e-14, rtol=0)
    np.testing.assert_allclose(D, direct, atol=3e-15, rtol=0)
    observed = c2_pilot(n, steps)
    assert np.any(abs(observed[-1]) > 1e-6)
    np.testing.assert_allclose(Y, observed, atol=2e-17, rtol=0)
