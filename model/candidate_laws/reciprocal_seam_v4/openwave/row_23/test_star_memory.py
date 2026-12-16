"""Independent native comparison and error enclosures for the AD memory."""

from math import pi
import json

from flint import acb, arb, ctx
import numpy as np

from . import star_memory as s


def test_two_writes_and_held_record():
    sector, order, codes = s.apparatus()
    assert codes == [0, -4, 156, 152, -8, 160]
    assert [sum(x * x for x in sector.fluxes[i]) for i in order] == [
        2,
        10,
        10,
        18,
        26,
        26,
    ]
    g, chi = s.calibration()
    native = np.column_stack([sector.evolve(2, np.eye(6)[i])[order] for i in order])
    u = s.action(g, chi)
    np.testing.assert_allclose(native, np.exp(-4j * chi) * u, atol=1e-13, rtol=0)
    pred = s.projected(g, chi, 16)
    for n, x in enumerate(pred):
        np.testing.assert_allclose(
            x, np.linalg.matrix_power(u, n)[:4, 0], atol=1e-13, rtol=0
        )
    ref = json.loads(s.OUT.read_text())
    for k, v in s.report().items():
        if k == "placement":
            assert list(v) == ref[k]
        elif isinstance(v, dict):
            for field, value in v.items():
                np.testing.assert_allclose(value, ref[k][field], atol=1e-12, rtol=0)
        else:
            np.testing.assert_allclose(v, ref[k], atol=1e-12, rtol=0)


def test_hidden_control_and_elimination():
    g, chi = s.calibration()
    u = s.action(g, chi)
    p, row, v = s.witness(u)
    for turn in (
        np.diag([1j, -1]),
        np.array([[0, 1], [1, 0]]),
        -np.eye(2),
        np.array([[1, 1], [-1, 1]]) / np.sqrt(2),
    ):
        alt = u.copy()
        alt[4:] = turn @ u[4:]
        alpha = turn.sum() / 2
        rates = abs(np.linalg.matrix_power(alt, 3)[[0, 3], 0]) ** 2
        assert (
            abs(row @ (p - rates) - (1 - alpha.real + v * (1 - abs(alpha) ** 2)))
            < 1e-13
        )
        if abs(alpha - 1) < 1e-12:
            for k in range(8):
                np.testing.assert_allclose(
                    np.linalg.matrix_power(alt, k)[:, 0],
                    np.linalg.matrix_power(u, k)[:, 0],
                    atol=1e-14,
                    rtol=0,
                )
    for z in np.exp(1j * np.array([0.0, pi / 4, pi])):
        direct = u[:4, :4] + z * u[:4, 4:] @ np.linalg.solve(
            np.eye(2) - z * u[4:, 4:], u[4:, :4]
        )
        stripped = s.blocks(g, chi)[0].conj().T @ direct
        d = stripped.diagonal()
        r, _ = s.factor(g, chi, z)
        assert abs(d[1] * d[2] / (d[0] * d[3]) - r) < 1e-14
        assert abs(abs(r) - 1) < 1e-14


def test_second_launch_and_uniform_bound():
    sector, order, _ = s.apparatus()
    ac = s.second_launch(sector, order)
    assert ac["flux_BC_AB_CD"] == (0, -1, -3)
    u = s.action(*s.calibration())
    p, _, _ = s.witness(u)
    hop = abs(u[4, 1]) ** 2
    np.testing.assert_allclose(ac["period_1"][4:], [hop, 0], atol=1e-14, rtol=0)
    np.testing.assert_allclose(ac["period_1_CD_swap"], hop, atol=1e-14, rtol=0)
    for angle in (0, 0.0003, 0.4, pi):
        c, d = np.cos(angle / 2), np.sin(angle / 2)
        phase = np.diag(np.exp(1j * angle * np.array([2, 1])))
        turn = np.array([[c, -d], [d, c]]) @ phase
        alt = u.copy()
        alt[4:] = turn @ u[4:]
        tau = abs(alt[5, 1]) ** 2
        assert abs(tau - hop * abs(turn[1, 0]) ** 2) < 1e-14
        eps = max(abs(p - abs(np.linalg.matrix_power(alt, 3)[[0, 3], 0]) ** 2))
        bound = 6 * np.sqrt(eps) + 2 * np.sqrt(tau / 0.499)
        assert np.linalg.norm(alt - u, 2) <= bound + 1e-14
        if angle in (0, pi):
            key = "period_2_AC_BD" + ("_swap" if angle == pi else "")
            np.testing.assert_allclose(
                abs((alt @ alt)[1:3, 1]) ** 2, ac[key], atol=1e-14, rtol=0
            )


def enclosure(g, chi):
    """Direct symmetric calculation on (AD, AC=BD, BC, AB=CD)."""
    i = acb(0, 1)

    def turn(d):
        w = (g * g + d * d).sqrt()
        f = (-i * (g + d)).exp()
        a, b = f * w.cos(), f * i * w.sin() / w
        return a + b * d, b * g, a - b * d

    left, r, h = turn(4 * chi)
    a, b, c = [(-8 * i * chi).exp() * x for x in turn(8 * chi)]

    def advance(x, y, z, q):
        m = a * y + b * q
        n = (-16 * i * chi).exp() * z
        return (
            left * left * x + 2 * left * r * m + r * r * n,
            left * r * x + (left * h + r * r) * m + r * h * n,
            r * r * x + 2 * r * h * m + h * h * n,
            (-24 * i * chi).exp() * (b * y + c * q),
        )

    x, y, z, q = advance(*advance(1, 0, 0, 0))
    a0, _, a1, _ = advance(x, y, z, 0)
    b0, _, b1, _ = advance(0, 0, 0, q)
    ph0, ph1 = a0.conjugate() * b0, a1.conjugate() * b1
    det = 4 * (ph0.imag * ph1.real - ph0.real * ph1.imag)
    weights = -2 * ph1.imag / det, 2 * ph0.imag / det
    return abs(x) ** 2, [abs(a0 + b0) ** 2, abs(a1 + b1) ** 2], weights


def test_calibration_and_sign():
    with ctx.workprec(120):
        read = json.loads(s.stars.OUT.read_text())["means_1_2_marked_3"]["AD"]
        one, two, mark = [arb(x, "1e-7") for x in read[:3]]
        p = 1 - mark / (2 * one)
        t = 1 - two / (4 * one)
        w = t.sqrt().asin()
        g, chi = w * (p / t).sqrt(), w * (1 - p / t).sqrt() / 4
        assert g.contains(arb.pi() / 4) and chi.contains(arb(1) / 108)
        omega = (g * g + 64 * chi * chi).sqrt()
        assert (g * omega.sin() / omega) ** 2 > arb("0.499")
        yes, pred, row = enclosure(g, chi)
        no, _, _ = enclosure(g, -chi)
        assert yes < 0.117 and no > 0.126
        assert min(row) > 0 and sum(row) < 9
        for val, target in zip(pred, [0.43737160, 0.06653618], strict=True):
            assert abs(val - target) < 0.0005
