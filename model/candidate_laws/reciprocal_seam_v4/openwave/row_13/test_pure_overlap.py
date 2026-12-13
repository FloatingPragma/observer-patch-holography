"""Exact seven-delay pure-state certificate, with a direct port replay."""

from fractions import Fraction as F
import json

import numpy as np

from . import phase_witness as w


# A post-hoc least-squares proposal only. Ordered real parts then imaginary parts.
D = 10**8
POINT = np.array(
    [
        5374465,
        21390526,
        16935255,
        -4934023,
        12419534,
        62221115,
        -4241098,
        -36193525,
        -9835756,
        -21466345,
        5885804,
        -3400740,
        -18715663,
        -9705064,
        10654219,
        -1609172,
        8050803,
        14866898,
        -5941618,
        -20229988,
        -19546512,
        -19599422,
        -9207872,
        -47698941,
        -19440623,
        6145739,
        -46938121,
        14065278,
        25437194,
        12600485,
        -32881892,
        -7652624,
        27951785,
        20747332,
        -2737182,
        -716040,
        33356829,
        27945177,
        11038412,
        3464439,
        17453912,
        11194602,
        -19695888,
        -643211,
    ],
    dtype=object,
)


def ports():
    data = json.loads(w.SOURCE.read_bytes())
    assert data["unit"] == w.UNIT == 10**7
    return data["sweep_ports"]


def forms():
    """Hermitian quadratures in units 1/(2 UNIT). Signs are compact minus split."""
    a, b = np.zeros((2, 16, 22, 22), dtype=object)
    for src, out in zip(w.calibrated(ports()), (a, b), strict=True):
        out[:14, :6, :6] = src[:14, :6, :6]
        out[:14, 6:, 6:] = -src[:14, 6:, 6:]
    a[-2, :6, :6] = (2 * w.UNIT // 10) * np.eye(6, dtype=int)
    a[-1, 6:, 6:] = (2 * w.UNIT // 10) * np.eye(16, dtype=int)
    r = w.hermitian(a, b)
    assert np.array_equal(r, r.swapaxes(1, 2))
    rows = np.concatenate((a, b), axis=2).reshape(16, -1)
    return r, rows @ rows.T


def test_integer_certificate():
    # All products use Python integers. J and G have denominators uD and u².
    r, g = forms()
    u = 2 * w.UNIT
    assert F(POINT @ POINT, D**2) < F(1415, 1000) ** 2
    f = (r @ POINT) @ POINT
    f[-2:] -= u * D**2 // 10
    assert f @ f < (u * D**2 // 10**7) ** 2
    j = 2 * (r @ POINT)
    h = j @ j.T
    w.positive(300**2 * h - (u * D) ** 2 * np.eye(16, dtype=object))
    w.positive(18**2 * h - D**2 * g)


def test_fixed_point_bounds():
    delta = F(2, 10**5)
    assert F(3, w.UNIT) ** 2 * 14 * (6**2 + 16**2) < delta**2
    radius = F(1, 40)
    length = F(1415, 1000) + radius
    assert 300 * (F(1, 10**7) + delta * length**2) + 18 * radius**2 < radius
    assert 2 * 18 * radius + 2 * 300 * delta * length < F(92, 100)


def test_iteration_on_the_deposited_ports():
    r, _ = forms()
    m = np.array(r, float) / (2 * w.UNIT)
    v = np.array(POINT, float) / D
    j = 2 * (m @ v)
    b = j.T @ np.linalg.inv(j @ j.T)
    x = v.copy()
    for _ in range(8):
        error = (m @ x) @ x
        error[-2:] -= 0.1
        x -= b @ error
        assert np.linalg.norm(x - v) < 0.025
    z = x[:22] + 1j * x[22:]
    a, c = z[:6], z[6:]
    # Independently reconstruct raw complex moments, bypassing Hermitian forms.
    xy = 2 * np.array(ports(), float) / w.UNIT - 1
    moment = xy[:, 0] + 1j * xy[:, 1]
    diff = (moment[:, :6, :6] @ a) @ a.conj() - (moment[:, 6:, 6:] @ c) @ c.conj()
    assert max(abs(np.vdot(y, y) - 1) for y in (a, c)) < 1e-12
    assert max(abs(diff[:7])) < 1e-12
    score = np.column_stack((diff.real, diff.imag)).ravel()[:16] @ w.SHORT
    assert score / sum(map(abs, w.SHORT)) > 129 / w.UNIT
