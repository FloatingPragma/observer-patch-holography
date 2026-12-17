"""Numerically differentiate both metrics without using the conformal Ricci identity."""

import numpy as np

from .. import cross
from . import reversal as r


def clock_case(phi, v, extra=None, mismatch=0, coeff=8):
    eta = cross.ETA
    target = np.outer(v, v) + (3 - 9 * phi**2 + coeff * phi**4) * eta
    if extra is not None:
        target += extra
    # Prescribe the canonical Ricci tensor at y=0 by a quadratic conformal factor.
    H = -target / 2 + np.trace(eta @ target) * eta / 12
    rng = np.random.default_rng(1106)
    A = rng.normal(size=(4, 4))
    A = (A + A.T) / 2
    wave = -18 * phi + 4 * coeff * phi**3 + mismatch
    A[0, 0] = np.trace(A[1:, 1:]) - wave
    n = r.normals()
    rho = np.exp(-phi / 2)

    def clocks(sign):
        def metric(y):
            return eta * np.exp(y @ H @ y - sign * (phi + y @ v + y @ A @ y / 2) / 2)

        g = metric(np.zeros(4))

        def ric(h):
            raw = cross.einstein(metric, np.zeros(4), h) - 3 * g
            return raw - np.trace(np.linalg.solve(g, raw)) * g / 2

        z = (4 * ric(0.001) - ric(0.002)) / 3
        return np.diag(n @ z @ n.T) * rho ** (-sign)

    slopes = -rho / 2 * (n[[0, 1, 3, 5]] @ v)
    return r.reverse_rate(rho, slopes, clocks(1), clocks(-1))


def test_reversal_recovers_both_equations_and_the_omitted_clock():
    for phi, v in [
        (0.0, np.zeros(4)),
        (0.19, np.array([0.7, 0.4, -0.3, 0.03])),
        (-0.45, np.array([0.0, 1.0, 0.0, 0.0])),
    ]:
        data = clock_case(phi, v)
        assert abs(data["phi"] - phi) < 1e-14
        np.testing.assert_allclose(data["gradient"], v, atol=1e-14)
        assert max(abs(data["einstein_residual"])) < 3e-8
        assert abs(data["scalar_residual"]) < 3e-8
        assert abs(data["odd_clock"][10] - data["held_odd"]) < 3e-8
        assert abs(data["potential_by_probe"][10] - data["held_potential"]) < 3e-8


def test_break_gravity_or_scalar_or_potential():
    v = np.array([0.03, -0.2, 0.09, 0.1])
    # A shear component evades the first seven. One diagonal tilt catches it.
    tilt = np.zeros((4, 4))
    tilt[1, 2] = tilt[2, 1] = 0.3
    data = clock_case(0.11, v, extra=tilt)
    assert abs(data["scalar_residual"]) < 3e-8
    assert max(abs(data["einstein_residual"][:7])) < 3e-8
    assert abs(data["einstein_residual"][7]) > 0.19
    data = clock_case(0.11, v, mismatch=0.27)
    assert abs(data["scalar_residual"] - 0.27) < 3e-8
    assert max(abs(data["einstein_residual"])) < 3e-8
    data = clock_case(-0.33, v, coeff=11)
    np.testing.assert_allclose(data["einstein_residual"], -3 * 0.33**4, atol=3e-8)
    assert abs(data["scalar_residual"] - 12 * (-0.33) ** 3) < 3e-8


def test_ten_normals_trace_seven_and_one_missing_component():
    inverse, _ = r.panel.decoder()
    n = r.normals()
    for i in range(10):
        tensor = np.zeros((4, 4))
        for (a, b), w in zip(r.panel.interval.MONOMIALS, inverse[:, i], strict=True):
            tensor[a, b] = tensor[b, a] = w
        obs = np.diag(n @ tensor @ n.T)
        np.testing.assert_allclose(obs[:10], np.eye(10)[i], atol=1e-14)
        assert abs(r.trace7(obs) - np.trace(cross.ETA @ tensor)) < 1e-13
