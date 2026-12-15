"""Independent contact, calibration and contaminating-phase tests."""

import json
from itertools import product
from math import pi

import numpy as np

from ...dynamics import Sector
from . import mark_phase as m


def test_native_turn_and_arbitrary_input():
    for i, j in product(range(1, 4), repeat=2):
        sector = Sector([(0, 1)], {0: i, 1: j}, [0])
        after = np.zeros(9, complex)
        for (a, b), z in zip(sector.words, sector.evolve(1), strict=True):
            after[3 * (a - 1) + b - 1] = z
        np.testing.assert_allclose(after, m.turn()[:, 3 * (i - 1) + j - 1], atol=2e-14)
    rng = np.random.default_rng(421)
    x = rng.standard_normal((12, 2, 3)) + 1j * rng.standard_normal((12, 2, 3))
    x /= np.linalg.norm(x, axis=(1, 2), keepdims=True) * 1.3
    rho = x @ x.conj().transpose(0, 2, 1)
    blank = m.transfer(m.signs(np.zeros((2, 2)), m.turn()))
    np.testing.assert_allclose(
        blank, [[0.5 - 0.5j, 0.5 + 0.5j], [0.5 + 0.5j, 0.5 - 0.5j]], atol=2e-15
    )
    odd = np.linalg.norm(x[:, 0] - x[:, 1], axis=1) ** 2 / 2
    for phase in (1, 1j, -1):
        raw = m.signs(rho, m.turn(extra=phase))
        assert abs(raw).max() <= 1 + 1e-14
        measured = m.slope(blank, m.transfer(raw), 1)
        np.testing.assert_allclose(measured, -2j * phase * odd, atol=2e-14)


def test_gain_invariance_and_duration_in_parallel():
    x = np.array([0.2 + 0.1j, 0.1 - 0.5j])
    rho = np.outer(x, x.conj())
    duration = -0.083

    def log_response(t, phase):
        angle = pi / 4 + duration * t
        block = rho * t / (1 + t * np.trace(rho))
        table = m.transfer(m.signs(block, m.turn(angle, phase)))
        gains = np.outer([2 + 0.3j * t, -1j + t], [1 - t, 0.3 + 1.6j])
        return np.log(m.ratio(table * gains))

    for phase in (1, 1j):
        eps = 1e-5
        # Forward stencil uses only nonnegative physical loadings.
        values = [log_response(eps * i, phase) for i in range(3)]
        actual = (-3 * values[0] + 4 * values[1] - values[2]) / (2 * eps)
        predicted = 4 * duration - 1j * phase * abs(x[0] - x[1]) ** 2
        np.testing.assert_allclose(actual, predicted, atol=3e-9, rtol=0)


def test_exact_mirror_and_calibration():
    for p, n_i in ((0, 0), (0.33, 0.2), (0.05, 0.48), (0.7, 0.4)):
        rho = np.array([[n_i, n_i - p], [n_i - p, n_i]])
        z = p / (2 - 2 * n_i - p)
        for angle in (0.03, 0.73, pi / 4, 0.91, 1.5):
            value = m.ratio(m.transfer(m.signs(rho, m.turn(angle))))
            recovered, bias = m.invert(value)
            np.testing.assert_allclose(recovered, angle, atol=2e-14, rtol=0)
            if z < 1:
                np.testing.assert_allclose(bias, z, atol=2e-14, rtol=0)
            dz = z * np.exp(2j * angle)
            np.testing.assert_allclose(
                value,
                (np.tan(angle) * (1 - dz) / (1 + dz)) ** 2,
                atol=1e-12,
                rtol=1e-12,
            )
            assert 4 * abs(angle - pi / 4) <= abs(np.log(abs(value))) + 1e-13
        fake = m.ratio(m.transfer(m.signs(rho, m.turn(extra=1j))))
        if p > 0:
            assert abs(fake) > 1.01


def test_pure_odd_ambiguity():
    # Both extreme stocks have a real cross ratio. The angle still agrees.
    odd = np.array([[0.5, -0.5], [-0.5, 0.5]])
    for angle in (0.25, pi / 4, 1.25):
        measured = m.ratio(m.transfer(m.signs(np.stack([odd * 0, odd]), m.turn(angle))))
        np.testing.assert_allclose(measured, np.tan(angle) ** 2, atol=2e-13, rtol=0)


def test_signed_contacts_and_translated_energies():
    stored = json.loads(m.OUT.read_text())["runs"]
    for row, prior in zip(m.report()["runs"], stored, strict=True):
        n = row["sweeps"]
        x = m.mark_dark.packet(n, row["width"])
        sums = [float((abs(z[:, 1:-1:2] - z[:, 2::2]) ** 2).sum()) for z in (x.T, x)]
        np.testing.assert_allclose(row["log_imag"], -np.array(sums), atol=3e-13, rtol=0)
        assert row["max_abs_real"] < 3e-14
        np.testing.assert_allclose(
            row["action_estimate"], prior["action_estimate"], atol=3e-8, rtol=0
        )
        np.testing.assert_allclose(row["flat"], prior["flat"], atol=1e-6, rtol=0)
        if n == 10240:
            assert 0.98 < row["action_estimate"] / row["flat"] < 1.02
        for key in ("sign_energy", "phase_estimate"):
            early, _, late = [q[key] for q in row["launches"]]
            np.testing.assert_allclose(late / early, 17 / 15, atol=1e-8, rtol=0)
        i = (len(x) - 4) // 2 + 1
        np.testing.assert_allclose(x, -x[:, ::-1], atol=4e-14, rtol=0)
        np.testing.assert_allclose(row["finite_modulus"], 1.0, atol=3e-14, rtol=0)
        np.testing.assert_allclose(
            row["finite_odd"], row["contact_price"] * row["empty"], atol=5e-14, rtol=0
        )
        np.testing.assert_allclose(
            row["site_occupancy"],
            np.linalg.norm(x[:, i]) ** 2 * row["empty"],
            atol=5e-14,
            rtol=0,
        )
        if "pulse" in row:
            measured = m.slope(
                *(m.transfer(np.array(prior[k])) for k in ("blank", "pulse")),
                prior["empty"],
            )
            np.testing.assert_allclose(
                measured,
                -1j * np.linalg.norm(x[:, i] - x[:, i + 1]) ** 2,
                atol=5e-14,
                rtol=0,
            )
            np.testing.assert_allclose(
                row["contact_price"], -measured.imag / 2, atol=5e-14, rtol=0
            )
