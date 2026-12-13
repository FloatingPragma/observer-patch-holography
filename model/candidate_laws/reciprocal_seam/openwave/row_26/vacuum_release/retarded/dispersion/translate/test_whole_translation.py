"""Controls for free release and for the commissioned charge comparison."""

from itertools import product
from fractions import Fraction
from math import comb, factorial

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate import (
    paths as p,
    parity as m,
)


def test_orders_and_gaps():
    data = p.run()
    assert data["histories"] == factorial(32) // (2880 * 24**4)
    assert Fraction(data["matched_coefficient"]) == Fraction(1, 2880 * 24**4 * 2**32)
    assert data["gaps"] == [dict(pair=[0, 4], outer=[0]), dict(pair=[0, 4], outer=[4])]
    for x in range(-9, 10):
        for y in range(-9, 10):
            if x % 3 == y % 3 != 0:
                assert p.forward(p.forward((x, y))) == (x, y + 3)
    # Sum a position report over all splits of any shortest history.
    assert sum((-1) ** j * comb(32, j) * (9 + j) for j in range(33)) == 0
    # One moving marker on an isolated bond can respond at order one.
    assert sum((-1) ** j * comb(1, j) * (9 + j) for j in range(2)) != 0


def test_every_local_path_and_electric_write():
    a, b, routes = m.pairings()
    for row in range(-2, 3):
        block = [r for r in routes if p.key(r[0])[0] == row]
        assert len(block) == 3
        x, y = [
            {z: w for z, w in side.items() if p.key(z)[0] == row} for side in (a, b)
        ]
        _, current = p.track_paths(x)
        for bits in product((0, 1), repeat=3):
            first, j = m.trial(x, zip(block, bits, strict=True))
            second, other = m.trial(
                y, reversed(list(zip(block, [1 - move for move in bits], strict=True)))
            )
            assert first == second
            assert all(
                j.get(e, 0) - other.get(e, 0) == current.get(e, 0)
                for e in j.keys() | other.keys() | current.keys()
            )


def test_visibility_from_fourier_modes():
    # Sum squared Fourier coefficients directly, no Green function differences.
    receipt = p.run()
    n = 96
    u, v = np.mgrid[:n, :n] * (2 * np.pi / n)
    lam = 6 - 2 * (np.cos(u) + np.cos(v) + np.cos(u - v))
    lam[0, 0] = 1
    amp = sum(w * np.exp(1j * (x * u + y * v)) for x, y, w in receipt["curl"])
    assert abs(amp[0, 0]) < 1e-12
    variance = np.mean(abs(amp) ** 2 / (36 * lam**1.5 * np.sqrt(1 - lam / 36)))
    assert abs(np.exp(-variance / 2) - receipt["blank_overlap"][str(n)]) < 1e-11


def test_count_parity_and_sign():
    data = m.read()
    assert data["matched_parity"] == [0, 1, -1, 0]
    assert data["outcomes"] == 32768
    assert 0.80365 < data["blank_parity_pi_over_two"] < 0.80367
    # Construct both output columns as tensor products of half-turns.
    columns = [np.array([1.0 + 0j]), np.array([1.0 + 0j])]
    for _ in range(15):
        columns = [
            np.kron(a, b) / np.sqrt(2)
            for a, b in zip(columns, ([1, 1j], [1j, 1]), strict=True)
        ]
    signs = np.array([(-1) ** i.bit_count() for i in range(1 << 15)])
    for angle in (0.12, -0.95, 1.68):
        amp = (columns[0] + np.exp(1j * angle) * columns[1]) / np.sqrt(2)
        # Sums over 2**15 amplitudes: allow rounding of any platform's BLAS.
        assert abs(signs @ abs(amp) ** 2 - np.sin(angle)) < 1e-12
        assert (
            abs((signs[::2] @ abs(amp[::2]) ** 2 + signs[::2] @ abs(amp[1::2]) ** 2))
            < 1e-12
        )


def test_source_from_independent_owner_laplacian():
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate import (
        static as s,
    )
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    # Pinned inverse of the honeycomb graph Laplacian, no scalar kernel.
    n = 24

    def ident(z):
        return ((z[0] // 3 % n) * n + z[1] // 3 % n) * 2 + z[0] % 3 - 1

    edges = []
    for i, j, r in product(range(n), range(n), (1, 2)):
        z = (3 * i + r, 3 * j + r)
        edges.append((ident(z), ident(z), 3))
        edges.extend((ident(z), ident(w), -1) for w in p.k.neighbours(z))
    i, j, v = zip(*edges, strict=True)
    lap = coo_matrix((v, (i, j)), shape=(2 * n * n,) * 2).tocsc()
    assert (lap - lap.T).nnz == 0
    charge = np.zeros((2 * n * n, 4))
    for z, w in zip(s.drive.POINTS, s.sources().T, strict=True):
        charge[ident(z)] = w
    phi = np.vstack([np.zeros(4), spsolve(lap[1:, 1:], charge[1:])])
    np.testing.assert_allclose(lap @ phi, charge, atol=1e-13)
    E, _ = p.mesh.grid(n)
    for radius in (0, 7, 8):
        y = s.drive.POINTS + 3 * radius * s.drive.U[1]
        observed = phi[[ident(z) for z in y]].T @ s.sources()[0]
        expected = (
            s.sources()
            @ np.array([[p.mesh.potential(E, z, w) for w in y] for z in s.drive.POINTS])
            @ s.sources()[0]
        )
        np.testing.assert_allclose(observed, expected, atol=1e-12)


def test_source_inversion():
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate import (
        static as s,
    )

    x = s.survey(768)
    y = s.survey(1536)
    assert x["isolated_phase_per_count"][1] > x["isolated_phase_per_count"][0] + 0.015
    assert (
        abs(y["isolated_phase_per_count"][2] - y["isolated_phase_per_count"][3]) < 1e-14
    )
    for radius, raw in y["readings"].items():
        assert raw["parity"][2] < 0 < raw["parity"][3]
        assert (
            np.max(np.abs(np.subtract(x["readings"][radius]["parity"], raw["parity"])))
            < 1e-6
        )
