"""Independent checks on the charge sectors, transfer and continued colour reading."""

from itertools import product
import json
import math
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.meter import (
    meter as m,
)


def close(actual, expected, atol=1e-12):
    np.testing.assert_allclose(actual, expected, atol=atol, rtol=0)


class MeterTest(unittest.TestCase):
    def test_opposite_and_echo(self):
        frames = m.frames()
        for j, axis in enumerate(frames[0]):
            for t in (math.pi, math.pi / 2, -0.37):
                col, weak = m.pulse_pair(frames, j, t)
                close(col, m.outer(axis) + np.exp(1j * t) * (np.eye(3) - m.outer(axis)))
                close(weak, np.exp(-1j * t) * np.eye(2))
        _, basis, sign, echo = m.controls()
        close(basis.conj().T @ basis, np.eye(2))
        close(sign[0] @ basis, basis @ np.diag([-1.0, 1.0]))
        close(sign[1], -np.eye(2))
        close(echo[0] @ basis, 1j * basis)
        close(echo[1], -1j * np.eye(2))

    def test_native_routes_and_unread_flux(self):
        for chi, eta in product((0.0, 0.7), (-0.12, 0.0, 0.15)):
            b = 0.731
            _, _, bridge, transfer, full = m.circuit(b, (chi, eta))
            close(bridge.conj().T @ bridge, np.eye(8))
            # The charge of L changes by -4 on L -> R and +4 on R -> L.
            s = np.array([[0, np.exp(4j * eta)], [np.exp(-4j * eta), 0]])
            actual = np.zeros((8, 8), complex)
            for c, a, o in product(range(2), repeat=3):
                i = 4 * c + 2 * a + o
                close(transfer @ bridge[:, i], -1j * bridge[:, 4 * a + 2 * c + o])
                actual[i // 2 * 2 : i // 2 * 2 + 2, i] = -np.exp(-1j * b / 2) * (
                    np.cos(b / 2) * np.eye(2)[:, o]
                    + (-1) ** c * 1j * np.sin(b / 2) * s[:, o]
                )
            close(full @ bridge, bridge @ actual)

    def test_mixed_environment_and_independent_replacements(self):
        # A different electric phase in each block. The input may correlate the order
        # with that phase, and the reset law may change between ticks.
        rng = np.random.default_rng(38200)
        b = -0.86
        blocks = []
        for eta in (0.1, 0.8, 1.1):
            _, basis, g, _, f = m.circuit(b, (-0.5, eta))
            blocks.append((g.conj().T @ f @ g, eta))
        rho = np.array([[0.4, 0.3 + 0.09j], [0.3 - 0.09j, 0.6]])
        predicted = 2 * rho[0, 1]
        for _ in range(5):
            out = np.zeros((2, 2), complex)
            x = 0
            for w, (unitary, eta) in zip(rng.dirichlet([2, 3, 4]), blocks, strict=True):
                v = rng.normal(size=2) + 1j * rng.normal(size=2)
                v /= np.linalg.norm(v)
                out += w * m.renew(unitary, rho, m.outer(v))
                x += w * 2 * (v[0].conjugate() * v[1] * np.exp(4j * eta)).real
            rho = out
            predicted *= np.cos(b) + 1j * x * np.sin(b)
            measured, banks = m.tomography(rho, basis)
            close(measured, predicted)
            close(np.diag(rho), [0.4, 0.6])
            close(np.sum(banks, axis=1), np.ones(4))
            self.assertTrue(np.min(banks) >= -1e-13)

    def test_counts_and_control(self):
        data = m.run()
        saved = json.loads((m.HERE / "readings.json").read_bytes())
        self.assertEqual(data["mesh_sha256"], saved["mesh_sha256"])
        for name, rows in data["readings"].items():
            for row, receipt in zip(rows, saved["readings"][name], strict=True):
                close(row["probabilities"], receipt["probabilities"], 1e-11)
        final = {name: rows[-1] for name, rows in data["readings"].items()}
        close(final["flat"]["phase_mod_2pi"], -final["reversed"]["phase_mod_2pi"])
        close(final["flat"]["visibility"], final["reversed"]["visibility"])
        close(final["order_copied"]["phase_mod_2pi"], 0)
        close(final["sharp_even"]["visibility"], 1, 1e-11)
        self.assertGreater(final["flat"]["visibility"], 0.99)
        self.assertGreater(
            abs(
                final["flat"]["same_pair_phase_mod_2pi"]
                - final["flat"]["phase_mod_2pi"]
            ),
            0.3,
        )


if __name__ == "__main__":
    unittest.main()
