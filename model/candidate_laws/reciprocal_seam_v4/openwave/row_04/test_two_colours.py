"""Two endpoint trials at the same fourth count, with no intervening reading."""

from fractions import Fraction
from itertools import product

import numpy as np

from . import local
from ..onset import choice

ONE = np.eye(3)
A, B = ONE[[0, 2, 1]], ONE[[1, 0, 2]]


def visit(s, z):
    even, odd = (ONE + s) / 2, (ONE - s) / 2
    return even + z * odd, np.sqrt(1 - abs(z) ** 2) * odd


def histories(a, b, owner):
    # Columns index the unobserved records of four independent apparatuses.
    out = ONE[:, [owner]]
    for s, z in [(A, a), (B, b)] * 2:
        out = np.column_stack([k @ out for k in visit(s, z)])
    return local.compare(local.terminal(out))


def fourth(a, b):
    x = histories(a, b, 0).diagonal().real
    z = histories(a, b, 2).diagonal().real
    return np.array([x[0], z[2], x[2], z[0]])


def test_native_locations_and_local_signs():
    chart = local.check_chart()
    assert chart["manifest_sha256"] == (
        "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
    )
    for tag in (2, 3):
        x = local.launch(chart, tag, 0)
        z = local.launch(chart, tag, 12)
        for s, expected in ((x, [2, 10, 4]), (z, [13, 1, 2])):
            terminal = local.terminal(local.packet(s, 4))
            np.testing.assert_allclose(
                terminal["ZZZ"][list(local.SITES)] * 16, expected, atol=2e-13, rtol=0
            )
        xy = local.terminal(local.packet(x, 2))["XYY"]
        assert abs(xy @ (local.ANSWERS[:, 0] * local.ANSWERS[:, 1]) - 1) < 1e-13


def test_any_odd_environment_and_phase_controls():
    def home(z, t, u):
        return (1 - t) ** 2 + (1 - u) * (t**2 - z.imag**2 / 2)

    for a, b in product([1, -1, 0, 1j, -1j, -0.3 - 0.9j, 0.27 + 0.11j], repeat=2):
        s, t = (1 - a.real) / 2, (1 - b.real) / 2
        np.testing.assert_allclose(
            fourth(a, b)[:3], [home(b, t, s), home(a, s, t), s * t], atol=1e-14, rtol=0
        )
        phase = choice.selected(a, b)
        np.testing.assert_allclose(
            [phase["ordered"], phase["remote"]],
            [b.imag / 2, (1 - a.imag) / 2],
            atol=1e-14,
            rtol=0,
        )
    for a, b in product([1j, -1j], repeat=2):
        np.testing.assert_allclose(
            fourth(a, b) * 16, [2, 2, 4, 13 if a == b else 9], atol=2e-14, rtol=0
        )

    # Fair transfer matches the direct trip; a leaky turn matches both returns.
    np.testing.assert_allclose(fourth(0, 0)[:3], [3 / 8, 3 / 8, 1 / 4])
    leaky = -0.5 - 1j * np.sqrt(5 / 8)
    np.testing.assert_allclose(fourth(leaky, leaky)[:3], [1 / 8, 1 / 8, 9 / 16])
    assert abs(local.score(histories(0, 0, 0), histories(0, 0, 0))) > 0.25


def test_unconditional_spatial_bound_and_private_subsystem():
    # Even with parity records and variable contacts. Validate the intertwiner
    # on all six columns, including colour coherences, in the full three-qutrit chart.
    v = np.zeros((27, 6))
    for j, k in product(range(3), range(2)):
        v[(1 + k) * 3 ** (2 - j), 2 * j + k] = 1
    p = np.ones((3, 3)) / 3
    r = ONE[:, [0]]
    for s, i, z in [(A, 1, -1j), (B, 0, 0.15 + 0.31j), (A, 1, 0), (B, 0, -1)]:
        full = v.reshape(3, 3, 3, 6).swapaxes(i, i + 1).reshape(v.shape)
        np.testing.assert_array_equal(full, v @ np.kron(s, np.eye(2)))
        ks = visit(s, z)
        np.testing.assert_allclose(sum(k.conj().T @ p @ k for k in ks), p)
        r = np.column_stack([k @ r for k in ks])
        odd = local.odd(local.compare(local.terminal(r)))
        assert sum(odd[:2]) >= 1 / 3 - 1e-14
        assert abs(sum(odd) - 1) < 1e-14
    # The minimizing address is the sum of the uniform component and the
    # antisymmetric end-to-end mode, with weights 1/3 and 2/3.
    col = np.ones(3) / 3 + (ONE[0] - ONE[2]) / np.sqrt(3)
    assert abs(np.linalg.norm(col) - 1) < 1e-14
    assert abs(sum(local.odd(np.outer(col, col))[:2]) - 1 / 3) < 1e-14


def test_location_noise_given_exact_chart_premise():
    e = Fraction(1, 1000)
    r_max = Fraction(1, 8) + e
    q_min, q_max = Fraction(1, 4) - e, Fraction(1, 4) + e
    hi = 4 * (r_max + q_max) / 3
    lo = 3 * q_min / (4 * (r_max + q_min))
    assert lo == Fraction(498, 1000)
    defect = 2 * (r_max + q_max - 3 * lo / 4) / (1 - hi)
    assert 1 - defect > Fraction(9929, 10000) ** 2
