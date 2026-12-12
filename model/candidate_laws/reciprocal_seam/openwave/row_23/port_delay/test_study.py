"""Independent frequency sums and controls for the receiver-only comparison."""

import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_23.port_delay import study


class Test(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = study.run()
        cls.a = study.setup()
        cls.k, v = np.linalg.eigh(cls.a["K"])
        cls.k = cls.k[1:]
        cls.theta = np.arccos(1 - cls.k / 18)
        cls.spectra = np.array(
            [
                (u @ v[:, 1:]) ** 2 / (36 * 3 * np.sin(cls.theta))
                for u in cls.a["edges"].values()
            ]
        )

    def test_sharp_histories(self):
        t, C, A, _, strict, _ = study.source.chart(1)
        B = C.toarray() / np.sqrt(A)
        K = B.T @ B
        omega = study.sqrtm(K @ (np.eye(len(A)) - K / 36) + self.a["zero"]).real
        for e, sign in strict.items():
            j = t.seams.index(e)
            initial = (6, 0) if sign == 1 else (0, 6)
            R, b = study.source_vectors(self.a, self.a["edges"][e], False)
            mass = {}
            for term in study.source.repair_terms(*initial):
                mark = term.flux != 0
                mass[mark] = mass.get(mark, 0.0) + float(term.amplitude) ** 2
                second = study.source.swap_term(term.left, term.right, term.flux)
                end = (
                    study.source.swap_term(second.left, second.right, second.flux)
                    if second.flux
                    else second
                )
                self.assertEqual(end.flux, 0)
                p = np.zeros(len(A))
                E = np.zeros(len(t.seams))
                for now in (term, second):
                    E[j] += now.flux - now.prior_flux
                    p -= B.T @ E / 3
                    E += B @ p / 3
                E[j] += end.flux - second.flux
                x = np.linalg.solve(K + self.a["zero"], B.T @ E)
                v = np.linalg.solve(
                    6 * study.sqrtm(omega).real, omega @ x + 1j * (p - K @ x / 6)
                )
                np.testing.assert_allclose(v, R @ b if mark else b, atol=2e-13, rtol=0)
            self.assertEqual(mass, {True: 0.5, False: 0.5})

    def test_direct(self):
        self.assertTrue((self.spectra > 0).all())
        for s, row in zip(self.spectra, self.r["records"], strict=True):
            for bank, curve in [
                ("registered", np.ones(26)),
                ("planted", 1 + self.k / (9 + self.k)),
            ]:
                d = row["cases"][bank]
                for n, p in d["click"].items():
                    f = (1 + np.cos(n * self.theta)) / 2
                    expected = np.array([(s * curve) @ f, (s * curve) @ (1 - f)])
                    np.testing.assert_allclose(
                        -np.expm1(-expected), p, rtol=0, atol=1e-12
                    )
                bands = self.k < study.BAND
                for i, mask in enumerate([bands, ~bands]):
                    observed = np.average(curve[mask], weights=s[mask])
                    self.assertAlmostEqual(d["hard_gain"][i], observed, places=10)
            self.assertLess(
                row["cases"]["registered"]["max_flat_prediction_error"], 1e-12
            )
            self.assertGreater(
                row["cases"]["planted"]["max_flat_prediction_error"], 0.0009
            )

    def test_coverage(self):
        for row in self.r["records"]:
            v = row["cases"]["planted"]
            self.assertGreater(v["guard_4m"], 1)
            self.assertGreater(
                np.diff(v["hard_gain"])[0], 2 * v["hard_difference_error"]
            )

    def test_monotone_certificate(self):
        # On every step function, hence any nondecreasing linear combination.
        H = (1 - np.cos(3 * self.theta)) / 2
        hi = self.k > study.BAND
        for s, r in zip(self.spectra, self.r["records"], strict=True):
            for i in range(1, len(s)):
                g = (np.arange(len(s)) >= i).astype(float)

                def delta(f):
                    return np.average(g, weights=s * f) - np.average(
                        g, weights=s * (1 - f)
                    )

                self.assertGreater(delta(H), 0)
                self.assertGreaterEqual(
                    delta(H) + 1e-12, r["monotone_factor"] * delta(hi)
                )

    def test_spectator(self):
        # Fixed arbitrary nonmonotone redistribution among the upper lines.
        w = np.array(self.r["weights"])
        P = np.array(
            [(1 + s * np.cos(n * self.theta)) / 2 for n, s in self.r["choices"]]
        )
        low = self.k < study.BAND
        np.testing.assert_allclose(w @ P, np.stack([low, ~low]), atol=1e-11, rtol=0)
        s = self.spectra[0].copy()
        s[~low] *= np.arange((~low).sum())
        self.assertAlmostEqual(w[0] @ P @ s, self.spectra[0][low].sum(), places=11)
        self.assertGreater(
            abs(w[0] @ (-np.expm1(-P @ s)) - self.spectra[0][low].sum()), 1e-5
        )

    def test_signed_blindness(self):
        # Even seven delays and all three sites miss a nonmonotone alternative.
        C = np.vstack(
            (np.ones_like(self.k), *[np.cos(n * self.theta) for n in study.HELD])
        )
        T = np.vstack([C * s for s in self.spectra])
        _, _, V = np.linalg.svd(T, full_matrices=True)
        h = 0.25 * V[-1] / max(abs(V[-1]))
        self.assertLess(np.max(abs(T @ h)), 1e-14)
        self.assertTrue((1 + h > 0).all())
        self.assertGreater(max(abs(h)), 0.249)
        self.assertGreater(
            max(abs(self.spectra[:, self.k < study.BAND] @ h[self.k < study.BAND])),
            1e-10,
        )


if __name__ == "__main__":
    unittest.main()
