"""Check the neutral group prediction without distant propagation data."""

from itertools import product
import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.groups import (
    scans as s,
)

CENTRES = np.vstack(([0.0, 0.0], 6 * s.U[::2]))
Q = np.array([-3, 1, 1, 1])


def integral(n):
    """Triangular reciprocal coordinates. Split each quadrant along its diagonal."""
    z, w = np.polynomial.legendre.leggauss(n)
    t = (z[:, None] + 1) / 2
    measure = t * w[:, None] * w[None, :] / 4
    u = np.pi * t
    out = np.zeros(2)
    for sign in (-1, 1):
        v = sign * u * (z[None, :] + 1) / 2
        a, b = np.expm1(1j * u), np.expm1(1j * v)
        lam = abs(a) ** 2 + abs(b) ** 2 + abs(a - b) ** 2
        # Symmetry under u,v interchange on the original integration square.
        weight = measure / (lam**1.5 * np.sqrt(1 - lam / 36))
        out += [
            np.sum(weight * (abs(a) ** 2 + abs(b) ** 2) / 2),
            np.sum(weight * abs(a + b) ** 2),
        ]
    return out


def test_flat_constants_and_blind_readers():
    k = integral(48)
    np.testing.assert_allclose(integral(24), k, atol=3e-13, rtol=0)
    assert abs(k[1] - 3 * k[0]) < 1e-13
    f1, f2 = np.exp(-np.outer(k, Q**2) / 72)
    m = 12 / f1
    result = s.calculate()
    assert result == json.loads((s.HERE / "scans.json").read_bytes())
    np.testing.assert_allclose(
        [result["flat_k1"], result["flat_k2"]], k, atol=1e-12, rtol=0
    )
    for name, b in (("unit", -0.5), ("control", 0.5)):
        group = result["groups"][name]
        for i, row in enumerate(group["counters"]):
            inertia, source, probe = s.weigh(row)
            assert abs(inertia - m[i]) < 1e-10
            assert abs(source - Q[i] ** 2 * f1[i] / 2) < 4e-11
            assert abs(probe + b * Q[i] ** 2 * f2[i]) < 2e-10
        assert abs(group["mass"] - m.sum()) < 2e-10
        assert abs(group["source"] - np.sum(Q**2 * f1) / 2) < 2e-10
        assert abs(group["receiver"] + b * np.dot(Q**2 * f2, m) / m.sum()) < 2e-10


def test_rotation_and_every_phase_kick():
    words = {}
    for name, orders in s.ORDERS.items():
        matrix = 0
        for winding, p in orders:
            z = np.exp(1j * winding * np.arange(6) * np.pi / 3)
            matrix = matrix + p * np.outer(z, z.conj())
        words[name] = matrix
        assert np.max(abs(matrix.imag)) < 1e-15
    # These samples generate the entire response to arbitrary local phases.
    for x, y in product(range(6), repeat=2):
        a, b = words["unit"][x, y], words["control"][x, y]
        if (x - y) % 6 in (1, 5):
            assert abs(a - 0.5) + abs(a - b) < 3e-15
        if (x - y) % 6 in (2, 4):
            assert abs(a + 0.5) + abs(a + b) < 3e-15


def test_all_spectator_inversions():
    # Integer oblique coordinates in thirds, without a floating angular fit.
    u = np.array([[1, 0], [0, 1], [-1, 1], [-1, 0], [0, -1], [1, -1]])
    v = u + np.roll(u, -1, axis=0)
    centres = np.vstack(([0, 0], 18 * u[::2]))
    assert np.all(Q @ centres == 0)
    spectators = np.array(list(product(range(6), repeat=3)))
    for i in range(4):
        others = np.delete(Q, i)
        for j in range(6):

            def pair(e, support):
                offsets = others @ v[support]
                return (offsets + Q[i] * v[e - 1], offsets + Q[i] * v[e])

            a, b = pair(j, spectators)
            x, y = pair((j + 3) % 6, (spectators + 3) % 6)
            np.testing.assert_array_equal(a + b, -(x + y))
            np.testing.assert_array_equal(a - b, -(x - y))
            np.testing.assert_array_equal(u[j], -u[(j + 3) % 6])


def test_ordered_angular_sum_with_individual_centres():
    # Keep all physical midpoint shifts in B_12 and B_21 of ASYMPTOTIC §4.
    for theta in (0, 0.237, 1.283):
        N = np.array([np.cos(theta), np.sin(theta)])
        P = np.array([-N[1], N[0]])
        for start, stop in product(CENTRES, repeat=2):
            leading = np.zeros(2)
            first = np.zeros(2)
            for a in s.U:

                def terms(b):
                    shift = stop - start + (b - a) / 2
                    return (
                        (a @ N) * (b @ N),
                        (a @ P) * (b @ P),
                        (a @ P) * (b @ N) + (a @ N) * (b @ P),
                        shift @ N,
                        shift @ P,
                    )

                def ordered(t, r):
                    ell, m, d, x, y = t
                    return x * (ell * r[0] / 2 + ell * r[1] - m * r[0]) - y * d * r[0]

                for j in range(6):
                    sides = [terms(s.U[j]), terms(s.U[(j + 1) % 6])]
                    for t, r in product(sides, repeat=2):
                        leading += s.V[j] * t[0] * r[0] / 6
                        first += s.V[j] * (ordered(t, r) + ordered(r, t)) / 6
            np.testing.assert_allclose(leading, 0, atol=1e-14)
            np.testing.assert_allclose(first, -3 * N / 16, atol=4e-14, rtol=0)


def test_independent_copy_law():
    groups = s.calculate()
    f = np.exp(-(Q**2) * integral(48)[0] / 72)
    mass = 12 * sum(1 / f)
    # K = sqrt(2)/(216π), c = 1/sqrt(6), F₂ = F₁³.
    predicted = (
        np.sqrt(6)
        / (64 * 216**2 * np.pi)
        * sum(Q**2 * f)
        * sum(Q**2 * f * f)
        / (4 * sum(1 / f))
    )
    unit, control = groups["groups"].values()
    for a, b in zip(unit["counters"], control["counters"], strict=True):
        assert (
            a["kicks"] == b["kicks"] and a["rim"] == b["rim"] and a["port"] != b["port"]
        )
    for row in groups["predictions"]:
        sign = 1 if row["receiver"] == "unit" else -1
        assert abs(row["per_source_mass"] - sign * predicted / mass) < 2e-17
        assert abs(row["inward"] - sign * row["source_copies"] * predicted) < 6e-16
