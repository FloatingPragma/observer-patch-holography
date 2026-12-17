"""Exact sphere moments and independent covariant tests for the scalar data."""

import math
from fractions import Fraction as Q

import numpy as np
import sympy as sy

from . import constraints as c


def average(poly, y):
    """Projected normalized S³ monomials via independent Gaussian moments."""
    ans = 0
    for powers, coeff in sy.Poly(poly, *y).terms():
        if any(i % 2 for i in powers):
            continue
        n = sum(powers) // 2
        num = math.prod(math.prod(range(1, p, 2)) for p in powers)
        ans += coeff * Q(num, 2**n * math.factorial(n + 1))
    return sy.expand(ans)


def test_ten_exact_projections():
    y = sy.Matrix(sy.symbols("y:4"))
    a = sy.Matrix([*sy.symbols("a:3"), 0])
    z, s, m = a.dot(y), y[3], a.dot(a)
    data = s * (z * z - (m - 1) / 7)
    velocity = 2 * s * z
    grad = sy.Matrix([data.diff(i) for i in y])
    current = velocity * (grad - y * y.dot(grad))
    for j in range(4):
        assert sy.expand(average(current[j], y) + c.tau_coeff(m) * a[j] / 2) == 0
        for i in range(j):
            assert average(y[i] * current[j] - y[j] * current[i], y) == 0
    assert c.tau_coeff(1) == -Q(7, 48)
    assert c.tau_coeff(Q(8, 57)) == 0
    assert c.tau_coeff(0) != 0  # multiplies z=0 on the fair mixture
    # Removing the degree-one correction changes the sharp-mixed interpolation.
    assert sy.expand(average(velocity * (y[3] * z * z).diff(y[3]), y)) == 0
    assert sy.expand(average(velocity * y[3] * y[0], y) - a[0] / 12) == 0


def test_hamiltonian_and_momentum_identities():
    z, s, m = sy.symbols("z s m")
    F = s * (z * z - (m - 1) / 7)
    P = 2 * s * z

    def euler(f):
        return z * f.diff(z) + s * f.diff(s)

    def lap(f):
        return m * f.diff(z, 2) + f.diff(s, 2) - euler(euler(f)) - 2 * euler(f)

    w = c.polynomial(c.scalar_terms(m), z, s)
    squared = m * F.diff(z) ** 2 + F.diff(s) ** 2 - euler(F) ** 2
    residual = -8 * (lap(w) + 3 * w) - (P**2 + squared - 18 * F**2)
    assert sy.expand(residual) == 0
    assert sy.expand(residual - 18 * F**2) != 0
    A, B = (c.polynomial(t, z, s) for t in c.vector_terms(m))
    contraction = m * A.diff(z) - z * euler(A) + B.diff(s) - s * euler(B)
    for var, V in ((z, A), (s, B)):
        divergence = (
            lap(V) - 3 * (z * A.diff(var) + s * B.diff(var)) + contraction.diff(var) / 3
        )
        assert (
            sy.expand(
                divergence - P * F.diff(var) - 2 * (c.tau_coeff(m) * z).diff(var) / 3
            )
            == 0
        )
    # Exact check of the gauge and the next coefficient in the projected trace.
    x, y, velocity = sy.symbols("x y velocity")
    data = {z: velocity * x, s: y, m: velocity**2}
    assert average(((m - z * z) * A - z * s * B).subs(data), [x, y]) == 0
    projected = average(w.subs(data) * (1 - x * x), [x, y])
    assert sy.expand(-8 * projected - c.tau_correction(velocity**2)) == 0
    assert c.tau_correction(1) == Q(11, 1920)


def test_weighted_gram_and_controls():
    c.verify()
    u = (0.6, 0.8, 0)
    for eps in (0.1, 0.05):
        forcing, trace, residual, _ = c.moments(u, eps)
        assert np.linalg.norm(residual) < 1e-14
        np.testing.assert_allclose(
            trace,
            -7 / 48 * (1 + 11 / 1920 * eps**2) * np.r_[u, 0.0],
            rtol=3e-9,
            atol=1e-14,
        )
        # A zero trace leaves the entire gradient moment. Reversing the
        # required trace without reversing velocity doubles this residual.
        assert np.isclose(np.linalg.norm(forcing), 7 / 96)
        assert np.isclose(np.linalg.norm(2 * forcing - residual), 7 / 48)


def tensor(t, i, point, frame, a, m):
    x = point * np.cos(t) + frame[:, i] * np.sin(t)
    triad = frame.astype(complex)
    triad[:, i] = frame[:, i] * np.cos(t) - point * np.sin(t)
    z, s = x @ a, x[3]
    dz, ds = a @ triad, triad[3]
    grad = np.zeros((3, 3), dtype=complex)
    for terms, d in zip(c.vector_terms(m), (dz, ds), strict=True):
        for (k, l), f in terms.items():
            if k:
                grad += float(f) * k * z ** (k - 1) * s**l * np.outer(dz, d)
            if l:
                grad += float(f) * l * z**k * s ** (l - 1) * np.outer(ds, d)
    return grad + grad.T - 2 * np.trace(grad) / 3 * np.eye(3)


def test_covariant_divergence():
    """Differentiate L(W) in parallel frames along great circles, without a Laplacian."""
    rng = np.random.default_rng(2026121715)
    for u in ((0.6, 0.8, 0), (0.2, -0.12, 0.39), (0, 0, 0)):
        a = np.r_[u, 0.0]
        m = a @ a
        for _ in range(6):
            basis, _ = np.linalg.qr(rng.standard_normal((4, 4)))
            point, frame = basis[:, 0], basis[:, 1:]

            div = sum(
                tensor(1j * 1e-20, i, point, frame, a, m)[i].imag / 1e-20
                for i in range(3)
            )
            z, s = point @ a, point[3]
            dF = 2 * s * z * (a @ frame) + (z * z - (m - 1) / 7) * frame[3]
            goal = 2 * s * z * dF + (2 / 3) * float(c.tau_coeff(m)) * (a @ frame)
            np.testing.assert_allclose(div, goal, rtol=0, atol=5e-15)


def test_measured_interval_and_fixed_ruler():
    data = c.registered()
    ray = data["ray"]
    z = Q(49, 80)
    exact = -Q(7, 48) * z - Q(3, 8) * Q(109, 256) * z**3
    assert ray["observed"][0] < exact < ray["observed"][1] < ray["without_trace"][0]
    assert ray["canonical"][1] < 0
    assert all(lo <= 0 <= hi for lo, hi in data["mixture"].values())
    # Differentiate an infinitesimal volume of transported normal markers
    # in canonical proper time, then divide by the observed lapse.
    a, t, F, P, tau, w = sy.symbols("a t F P tau w")
    phi = a * F + t * a * P * (1 + a**2 * w) ** -6
    vol = (1 + t * a**2 * tau) * sy.exp(-3 * phi / 4)
    rate = (vol.diff(t) / vol * sy.exp(phi / 4)).subs(t, 0)
    assert sy.expand(rate.diff(a, 2).subs(a, 0) / 2 - tau + 3 * F * P / 16) == 0


def test_general_pair_tensor_and_trace_readout():
    # Arbitrary pair tensor in NONLINEAR, without a rank-one assumption.
    x = sy.Matrix(sy.symbols("x:3"))
    s = sy.Symbol("s")
    y = x.col_join(sy.Matrix([s]))
    A, B, C, D, E, G = sy.symbols("A B C D E G")
    S = sy.Matrix([[A, B, C], [B, D, E], [C, E, G]])
    m = sy.Matrix(sy.symbols("m:3"))
    datum = s * (x.dot(S * x) - (S.trace() - 1) / 7)
    grad = sy.Matrix([datum.diff(v) for v in y])
    current = 2 * s * m.dot(x) * (grad - y * grad.dot(y))
    answer = (70 * S * m - (13 * S.trace() + 8) * m) / 672
    for i in range(3):
        assert sy.expand(average(current[i], y) - answer[i]) == 0
    assert average(current[3], y) == 0
    for i in range(4):
        for j in range(i):
            assert average(y[i] * current[j] - y[j] * current[i], y) == 0

    # The paired sum extracts tau, and the two pilots have opposite signed
    # projections with a factor of seven between their magnitudes.
    tau, r, a = sy.symbols("tau r a", positive=True)
    plus, minus = (tau - a) / sy.sqrt(r), (tau + a) * sy.sqrt(r)
    assert sy.simplify((sy.sqrt(r) * plus + minus / sy.sqrt(r)) / 2) == tau
    from .. import panel

    sites = panel.design()[0]
    np.testing.assert_array_equal(16 * sites[[55, 54]], [[7, 7, -7], [7, -7, 7]])
    np.testing.assert_array_equal((sites[55] + 7 * sites[54]) @ np.array([3, 4, 0]), 0)
