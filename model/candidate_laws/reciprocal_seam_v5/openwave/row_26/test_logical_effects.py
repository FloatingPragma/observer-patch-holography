"""Exact support and separate native coherent probes for the two deliveries."""

import json
from math import exp, sqrt

import numpy as np

from . import logical_effects as m
from .test_untagged import path


def test_exact_joint_gram_and_price():
    # Reuse integer propagation. sqrt(8) times each output has Gaussian integer
    # entries of modulus at most 2, so all the following dyadic products are exact.
    blocks = []
    for name, v in zip(m.u.ROUTES, m.deliveries(), strict=True):
        word = [*m.u.radii.BALANCED[name], 0, 2, 4, 6]
        a = np.array([path(i, word) for i in range(3)], dtype=object)
        den = 1 << (len(word) - 1)
        assert (a % den == 0).all()
        a = (a // den).astype(int)
        w = (a[:, 0] + 1j * a[:, 1]).T
        assert np.max(abs(w)) <= 2
        m.echo.d.close(v, w / sqrt(8))
        np.testing.assert_array_equal(w.conj().T @ w, 8 * np.eye(3))
        for j in range(0, 8, 2):
            np.testing.assert_array_equal(w[j + 1], w[j] * [-1, -1, 1])
        blocks.append(w)
    x, y = blocks
    np.testing.assert_array_equal(x[:, 0] + x[:, 1], y[:, 0] + y[:, 1])
    change = np.array([[1, 1, 0], [1, -1, 0], [0, 0, 1]])
    gram = (x @ change).conj().T @ (y @ change)
    np.testing.assert_array_equal(gram, np.diag([16, 8 + 8j, 6 - 2j]))
    assert 8**2 * 2 < 16**2 and 6**2 + 2**2 < 8**2


def test_native_coherent_control_and_even_arms():
    f = m.TURN[:, 0]
    z = m.TURN[:, 2]
    for state, ray in zip(
        m.coherent_inputs(), [f, z, z / sqrt(2) - (1 + 1j) * f / 2], strict=True
    ):
        m.echo.d.close(state, np.outer(ray, ray.conj()))
    centre, plus = m.deliveries()
    m.echo.d.close(centre @ f, plus @ f)
    # Losing the relative phase, even just by a forgotten d/b mark,
    # restores distinguishability using one inverse.
    inverse = m.echo.strip(m.echo.ph.reverse(m.u.radii.BALANCED["centre"]))
    for v, p in ((centre, 0), (plus, 1 / 8)):
        m.echo.d.close(np.linalg.norm((inverse @ v @ f)[6:]) ** 2, 0)
        m.echo.d.close(np.linalg.norm((inverse @ v)[6:, :2]) ** 2 / 2, p)
    for v, d, a in ((centre, 0, 1 / 2), (plus, 1 / 4, 1 / 4)):
        blank = np.outer(z, z)
        m.echo.d.close(v.conj().T @ m.meters() @ v, [d * blank, a * blank, m.P / 4])


def test_blind_changes_and_held_odd_counts():
    report = json.loads(m.OUT.read_bytes())
    assert m.report() == report
    assert 24 * exp(-2 * m.N * m.EPS**2) < 1.2e-8
    weights = np.array(report["tickets_24"]) / (1 << 24)
    t = 1 / 16
    for mode, other in (("load", 1), ("transfer", -1)):
        rec = report["records"][mode]
        for sign, counts in zip((-1, 1), rec["DB_AC_odd"], strict=True):
            zc = (0.5 - sign * t) / 2
            zp = (0.5 - other * sign * t) / 2
            law = [zp / 4, zc / 2 + zp / 4, (1 - zc - zp) / 4]
            assert np.max(abs(np.array(counts) / m.N - law)) < m.EPS
        target = np.array([0.5, other / 2])
        assert max(abs(rec["active_slopes"] - target)) < 2 * m.EPS / t
        assert abs(rec["odd_check"] - target.sum()) < 4 * m.EPS / t
        for (u, v), observed in zip(weights, rec["aperture_slopes"], strict=True):
            assert abs(observed - (u + other * v) / 2) < (
                (u + abs(2 * v - u)) * m.EPS / t
            )
            assert u > v
            # Blank weights satisfy the abstract positive contraction test.
            assert sqrt(u * v) + sqrt((1 - u) * (1 - v)) > sqrt(5 / 8)


def test_contraction_and_two_sharp_failures():
    # Assemble one common effect for each weighted blank score and a
    # simultaneous nonconstant active score. Check it on both full codes.
    v0, v1 = m.deliveries() @ m.TURN
    s = np.column_stack((v0, v1[:, 1:]))
    gram = s.conj().T @ s
    for u, v in np.array(m.report()["tickets_24"]) / (1 << 24):
        for mean, r in ((0, 0), (0.5, 0.25)):
            matrix = np.diag([mean, mean, u, mean, v]).astype(complex)
            matrix[0, [1, 3]] = matrix[[1, 3], 0] = r
            matrix[1, 3] = (1 + 1j) / 4 if mean else 0
            # Divide the required cross Gram in proportion to the two radii.
            positive = sqrt(u * v)
            negative = sqrt((1 - u) * (1 - v))
            matrix[2, 4] = ((3 - 1j) / 4) * positive / (positive + negative)
            matrix[3, 1] = matrix[1, 3].conjugate()
            matrix[4, 2] = matrix[2, 4].conjugate()
            for form in (matrix, gram - matrix):
                assert np.linalg.eigvalsh(form).min() >= -1e-12
            dual = np.linalg.pinv(s)
            operator = dual.conj().T @ matrix @ dual
            for code, weight in ((v0, u), (v1, v)):
                basis = code @ m.TURN
                m.echo.d.close(
                    basis.conj().T @ operator @ basis,
                    np.diag([mean + r, mean - r, weight]),
                )
    # A yes with certainty on one vector and no with certainty on
    # another requires orthogonality. Both pairs violate this.
    c, p = m.deliveries()
    m.echo.d.close(abs(np.vdot(c[:, 0], p[:, 1])) ** 2, 1 / 8)
    m.echo.d.close(abs(np.vdot(c[:, 2], p[:, 2])) ** 2, 5 / 8)


def test_sharp_width_on_the_coherent_banks():
    f, z, coherent = m.coherent_inputs()
    turn = m.TURN
    # Unknown route contributions to the common line can be shifted
    # without changing any delivered statistic until one becomes singular.
    centre, plus = m.deliveries()
    for extra in (z, f):
        arm = (7 * coherent + extra) / 16
        labels = turn.conj().T @ arm @ turn
        x = labels[1:, 0]
        lower = (x.conj() @ np.linalg.pinv(labels[1:, 1:]) @ x).real
        delta = labels[0, 0].real - lower
        assert abs(delta - (7 / 144 if extra is z else 1 / 16)) < 1e-12
        rho = centre @ arm @ centre.conj().T + plus @ arm @ plus.conj().T
        for shift in (-delta, delta):
            first = arm + shift * f
            second = arm - shift * f
            for x in (first, second):
                assert np.linalg.eigvalsh(x).min() >= -1e-12
            m.echo.d.close(
                centre @ first @ centre.conj().T + plus @ second @ plus.conj().T,
                rho,
            )
