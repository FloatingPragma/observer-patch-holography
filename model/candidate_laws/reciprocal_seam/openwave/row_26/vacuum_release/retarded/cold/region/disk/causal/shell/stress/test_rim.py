"""Independent finite checks. All tested instruments use the same c2 update."""

import numpy as np
from fractions import Fraction
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell.stress import (
    rim as r,
)


def test_both_conservation_laws():
    rng = np.random.default_rng(563)
    _, lam, g = r.chart(20)
    for a in (0, 0.25, 0.5):
        z, b = rng.normal(size=(2, 20, 20))
        b -= b.mean()
        w, j, p, m, T = r.split(z, b, g, a)
        wn, _, _, mn, _ = r.split(*r.step(z, b), g, a)
        np.testing.assert_allclose(w.sum(), r.cost(z, b, lam, g), rtol=1e-13)
        np.testing.assert_allclose(p, mn, rtol=0, atol=1e-13)
        np.testing.assert_allclose(wn - w, -j.sum(axis=2), rtol=0, atol=1e-13)
        np.testing.assert_allclose(p - m, -T.sum(axis=2), rtol=0, atol=1e-13)
        for i in range(3):
            np.testing.assert_allclose(
                T[:, :, i], -r.shift(T[:, :, i + 3], i), rtol=0, atol=1e-13
            )
        # A moving list of owners. Compare the momentum change with the
        # measured traction after subtracting the owners just admitted.
        x, y = np.indices(w.shape)
        past = x < 8
        now = x < 9
        entering = now & ~past
        outgoing = sum(T[past & ~r.shift(past, i), i].sum(axis=0) for i in range(6))
        np.testing.assert_allclose(
            p[now].sum(axis=0) - m[past].sum(axis=0) - p[entering].sum(axis=0),
            -outgoing,
            rtol=0,
            atol=3e-13,
        )


def test_velocity_calibration():
    n = 32
    _, lam, g = r.chart(n)
    for k in ((3, 5), (7, 0), (8, 11)):
        phase = 2 * np.pi * np.asarray(k) / n
        grad = 2 * np.sin(np.array(r.AXES[:3]) @ phase) @ r.U[:3]
        theta = 2 * np.arcsin(np.sqrt(lam[k]) / 6)
        v = grad / (18 * np.sin(theta))
        u = np.einsum("i,ijk->jk", phase, np.indices(lam.shape))
        z = np.cos(u)
        b = 3 * (z - np.cos(u + theta))
        w, _, p, _, T = r.split(z, b, g, 0.5)
        pressure = r.U.T @ T.sum(axis=(0, 1)) / 2
        np.testing.assert_allclose(p.sum(axis=(0, 1)) / w.sum(), 6 * v, atol=2e-13)
        np.testing.assert_allclose(pressure / w.sum(), 6 * np.outer(v, v), atol=2e-13)


def test_virtual_perturbation():
    # Differentiate the phase spectrum on changed weights without using
    # the resolvent or assuming that a sensor can change native face areas.
    n = 8
    rng = np.random.default_rng(882)
    _, lam, _ = r.chart(n)
    z, b, da = rng.normal(size=(3, n, n))
    dk = rng.normal(size=(n, n, 3))
    b -= b.mean()
    face, seam = r.variation(z, b, lam)
    C = np.array(
        [r.gradient(v.reshape(n, n))[:, :, :3].ravel() for v in np.eye(n * n)]
    ).T

    def work(h):
        scale = np.sqrt(1 + h * da.ravel())
        D = C / scale
        L = D.T @ ((1 + h * dk.ravel())[:, None] * D)
        val, V = np.linalg.eigh(L)
        val = np.maximum(0, val)
        theta = 2 * np.arcsin(np.sqrt(val) / 6)
        p = V.T @ (b.ravel() / scale)
        q = V.T @ (z.ravel() * scale) - p / 6
        return (
            np.sum((val * q * q + (1 - val / 36) * p * p) / np.sinc(theta / np.pi)) / 6
        )

    eps = 2e-5
    observed = (work(eps) - work(-eps)) / (2 * eps)
    expected = np.sum(dk * seam) - np.sum(da * face)
    np.testing.assert_allclose(observed, expected, atol=2e-8, rtol=1e-8)


def test_traction_ambiguity():
    # A divergence-free central-force wheel changes the weighted normal term.
    n = 64
    T = np.zeros((n, n, 6, 2))
    for d, (a, b) in enumerate(r.AXES):
        i, j = 16 + a, b
        T[16, 0, d] = r.U[d]
        T[i, j, (d + 3) % 6] = -r.U[d]
        for g in ((d + 2) % 6, (d - 2) % 6):
            T[i, j, g] = -r.U[g]
    np.testing.assert_allclose(T.sum(axis=2), 0, atol=1e-14)
    for i in range(3):
        np.testing.assert_allclose(T[:, :, i], -r.shift(T[:, :, i + 3], i), atol=1e-14)
    np.testing.assert_allclose(r.U.T @ T.sum(axis=(0, 1)), 0, atol=1e-14)
    row = r.cuts(16, r.chart(n)[0] <= 256, T)
    assert abs(row["signed"] - 1.5) < 1e-13


def test_nonzero_control_and_rigorous_limits():
    n = 48
    _, _, gain = r.chart(n)
    z = np.zeros((n, n))
    b = z.copy()
    b[16, 0] = 1
    b[0, 0] = -1
    observed = r.split(z, b, gain, 0)[-1][16, 0, 0, 0]
    assert abs(observed - r.filter_modes(b, gain)[16, 0] / 18) < 1e-14
    assert observed > 0.06
    assert Fraction(r.bound(16)["traction"]) < Fraction(74, 10**10)
    assert Fraction(r.bound(16)["area_force"]) < Fraction(28, 10**9)


def test_integer_stencil_identity():
    # Arbitrary z,B on the 19-face stencil. Diagonal and pair sums span
    # every quadratic coefficient. Use integer axial components times 36.
    points = [
        (i, j)
        for i in range(-2, 3)
        for j in range(-2, 3)
        if max(abs(i), abs(j), abs(i + j)) <= 2
    ]
    assert len(points) == 19
    unit = np.eye(38, dtype=np.int64)
    a, b = np.triu_indices(38, k=1)
    values = 3 * np.vstack([unit, unit[a] + unit[b]])
    assert values.shape == (741, 38)
    z = {xy: values[:, k] for k, xy in enumerate(points)}
    B = {xy: values[:, k + 19] for k, xy in enumerate(points)}
    A = np.array(r.AXES)

    def around(pt):
        x, y = pt
        E = np.stack([z[(x + i, y + j)] - z[pt] for i, j in r.AXES], axis=1)
        L = -E.sum(axis=1)
        return E, L, B[pt] - L // 3

    i = 0, 0
    e, L, P = around(i)
    jump = np.zeros((len(values), 2), dtype=np.int64)
    out = np.zeros_like(jump)
    for k, j in enumerate(r.AXES):
        f, M, Q = around(j)
        s = (P + Q) * (6 * e[:, k] + Q - P) - (B[i] + B[j]) * (
            6 * e[:, k] - B[j] + B[i]
        )
        jump -= s[:, None] * A[k]
        sq = B[i] ** 2 + B[j] ** 2 + P**2 + Q**2
        isotropic = sq - 2 * ((e * f).sum(axis=1) + e[:, k] * (M - L))
        out += 2 * e[:, [k]] * ((e + f) @ A) + isotropic[:, None] * A[k]
    np.testing.assert_array_equal(jump, -out)
