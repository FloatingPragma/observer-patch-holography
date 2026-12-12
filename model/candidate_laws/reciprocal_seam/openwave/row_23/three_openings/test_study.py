"""Independent oscillator, witness and spectral checks."""

import itertools
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_23.three_openings import study


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p, cls.e, _ = study.load()
        cls.z = study.fringes(cls.p)
        cls.data = study.run()
        cls.words = np.array(list(itertools.product([0, 1], repeat=3)))
        # Geometry and free spectrum rebuilt without the optical bank.
        t, C, A, _, _, _ = study.source.chart(1)
        B = C.toarray() / np.sqrt(A)
        k, V = np.linalg.eigh(B.T @ B)
        k = k[1:]
        cls.angle = np.arccos(1 - k / 18)
        r = B[[t.seams.index(e) for e in study.CONTACTS]] @ V[:, 1:] / np.sqrt(k)
        cls.L = (np.eye(3) - r @ r.T) / 12
        cls.G = np.einsum("ij,kj,j->jik", r, r, 1 / np.sin(cls.angle)) / 12

    def test_geometry(self):
        n = np.arange(len(self.z))
        matrix = n[:, None, None] * self.L + np.einsum(
            "nj,jab->nab", np.sin(np.outer(n, self.angle)), self.G
        )
        M, res, step = study.extract(self.p)
        np.testing.assert_allclose(M, matrix, rtol=0, atol=1e-10)
        self.assertLess(res, 1e-10)
        self.assertLess(step, 0.11)
        self.assertLess(self.data["sharp_matrix_error"], 1e-9)

    def test_joint_replay(self):
        # Reconstruct all 64 entries at the three predicted waits.
        d = self.words[:, None, :] - self.words[None, :, :]
        for row in self.data["joint"]:
            n = row["wait"]
            M = n * self.L + np.einsum("k,kij->ij", np.sin(n * self.angle), self.G)
            loss = np.einsum("k,kij->ij", 1 - np.cos(n * self.angle), self.G)
            phase = np.exp(-1j * np.einsum("ai,ij,aj->a", self.words, M, self.words))
            rho = (
                np.outer(phase, phase.conj())
                * np.exp(-np.einsum("abi,ij,abj->ab", d, loss, d))
                / 8
            )
            self.assertGreaterEqual(np.linalg.eigvalsh(rho)[0], -1e-12)
            target = phase / np.sqrt(8)
            fidelity = (target.conj() @ rho @ target).real
            self.assertGreater(fidelity, row["fidelity_lower"] - 1e-8)
            for i in range(3):
                m = np.moveaxis(target.reshape(2, 2, 2), i, 0).reshape(2, -1)
                ceiling = max(np.linalg.svd(m, compute_uv=False)) ** 2
                self.assertAlmostEqual(ceiling, row["cut_limits"][i], places=7)
                for j, b in enumerate(study.BITS):
                    col = int("".join(map(str, np.insert(b, i, 0))), 2)
                    self.assertAlmostEqual(
                        8 * rho[col + (1 << (2 - i)), col], self.z[n, i, j], places=9
                    )
            self.assertGreater(row["fidelity_lower"], row["biseparable_upper"] + 0.15)
            self.assertLess(row["copied_third_score"], row["biseparable_upper"])
            self.assertLess(row["shuffled_score"], row["biseparable_upper"])

    def test_binary_witness(self):
        for row in self.data["joint"]:
            n = row["wait"]
            M = self.e[:n].sum(0) * self.data["phase_per_write"] / 3
            phi = study.masked_phase(M)
            # Settings 0,+i,-i at probabilities 1/2,1/4,1/4.
            scores = 2 * np.stack([np.cos(phi), np.sin(phi), -np.sin(phi)], axis=-1)
            mean = (
                ((2 * self.p[n] - 1) * scores * np.array([0.5, 0.25, 0.25]))
                .sum(2)
                .mean(1)
            )
            np.testing.assert_allclose(mean, row["stabilizers"], atol=1e-11, rtol=0)
            self.assertGreater(
                row["fidelity_lower"] - 2 * self.data["joint_confidence_cost"],
                row["biseparable_upper"],
            )

    def test_sine_identity(self):
        w = study.weights()
        x = np.linspace(0, np.pi, 4001)
        u = np.ones_like(x)
        b = np.zeros_like(x)
        y = b.copy()
        for a in w:
            y += a * u
            b, u = u, 2 * np.cos(x) * u - b
        Q = (1 - np.cos(40 * x)) * np.mean(
            np.cos(np.outer(np.arange(-6, 7), x)), axis=0
        ) ** 32
        np.testing.assert_allclose(y, Q, atol=2e-13, rtol=0)

    def test_passive_control(self):
        self.assertLess(max(self.data["registered"]["relative_to_static"]), 7e-6)
        one = self.data["planted"]["one"]
        self.assertGreater(np.min(one["filtered_difference"]), 1.8e-5)
        two = self.data["planted"]["opposite"]
        self.assertLess(two["max_pair_matrix_change"], 1e-12)
        self.assertGreater(two["filtered_difference"][0][0], 3.7e-5)
        # A real cross line with one sign on a probe and its reverse on the other.
        planted = study.plant(self.p, 0.071, 0.00001, [[1, -1, 0]])
        s = study.screen(planted, self.L)
        self.assertLess(s["filtered"][0][1], -2e-6)
        self.assertGreater(s["pair_total_variation_upper"][0], 0.00001)

    def test_phase_washout(self):
        with self.assertRaises(AssertionError):
            study.extract(np.ones_like(self.p) / 2)
        # A stable receiver phase and linear drift add no filtered response.
        phase = (0.9 + 0.002 * np.arange(len(self.z)))[:, None, None]
        z = self.z * np.exp(1j * phase)
        p = np.stack((1 + z.real, 1 - z.imag, 1 + z.imag), axis=-1) / 2
        s = study.screen(p, self.L)
        np.testing.assert_allclose(
            s["filtered"], self.data["registered"]["filtered"], rtol=0, atol=2e-14
        )


if __name__ == "__main__":
    unittest.main()
