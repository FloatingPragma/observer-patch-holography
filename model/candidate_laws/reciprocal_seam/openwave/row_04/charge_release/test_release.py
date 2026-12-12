import json
from fractions import Fraction
import unittest
import numpy as np

from . import acquire as src, listen
from ..released_memory import ordinary
from ....electric import repair_terms, CHARGE_THIRDS


class ChargeRelease(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(src.RECORD.read_bytes())
        cls.f, cls.d, cls.angle, cls.info = src.source(None)
        cls.S = src.S
        cls.D = np.array(cls.data["prediction"]) @ [1, 1j] / cls.S

    def test_changed_reference(self):
        before = json.loads(ordinary.RAW.read_bytes())
        N = before["trials_per_setting"]
        raw = before["results"][0]["banks"][1]["observed"]["release"]["counts"][0]
        a, b = [sum(ordinary.contrast(t, N)) for t in raw]
        self.assertGreater(Fraction(a * a + b * b, N * N), Fraction(9950, 10000) ** 2)
        ctrl = self.data["inputs"]["scale_control"]
        self.assertGreater(ctrl["contrast"] / self.S, 0.99142)
        theta = Fraction(ctrl["scale"]) / 12
        self.assertGreater(theta, Fraction(9, 100))
        z = np.array(self.info["ordinary"]) @ [1, 1j] / self.S
        self.assertLess(abs(z[0]) - 0.0004, 1.0)
        self.assertGreater(abs(z[0]) - 0.0004, 0.9946)
        np.testing.assert_allclose(np.angle(z), self.angle, atol=1e-10)
        self.assertGreater(
            self.data["preparations"]["compensated"]["range_one"][0] / self.S, 0.99
        )
        self.assertLess(
            self.data["preparations"]["uncompensated"]["one"] / self.S, 0.81
        )

    def test_native_contacts(self):
        stock = np.full(80, 4)
        stock[self.data["inputs"]["extra"]] = [1, 2, 3] * 3
        stock[[1, 10, 25]] = 6
        stock[[3, 11, 66]] = 0
        self.assertEqual(sum(CHARGE_THIRDS[v] for v in stock), 0)
        for k, (left, right) in enumerate(self.f.edges):
            branches = repair_terms(stock[left], stock[right])
            if k in (4, 19, 38):
                self.assertEqual(sorted(t.flux for t in branches), [0, 0, 3, 3])
            else:
                self.assertEqual(len(branches), 1)
                self.assertEqual(branches[0].flux, 0)
        # The three compensated openings are the only pulses in the release.
        # Verify the controlled Fourier preparation is balanced before selection.
        self.assertAlmostEqual(np.linalg.norm(src.Q.conj().T @ src.Q - np.eye(2)), 0)

    def test_herald(self):
        # Coherent copy of total Hamming weight. Fourier phase gates act on
        # the moved word. At most one moved stock passes the exact-one flag.
        w = np.exp(2j * np.pi / 3)
        labels = np.array([[1, 1], [w, w.conjugate()], [w.conjugate(), w]]) / np.sqrt(3)
        np.testing.assert_allclose(
            labels @ labels.conj().T, src.Q @ src.Q.T, atol=1e-14
        )
        paths = np.array(
            [
                np.kron(
                    np.kron(src.native.J[:, a + 1], src.native.J[:, b + 1]),
                    src.native.J[:, c + 1],
                )
                for a, b, c in np.eye(3, dtype=int)
            ]
        )
        np.testing.assert_allclose(paths @ paths.T, np.eye(3), atol=1e-14)
        np.testing.assert_allclose(np.linalg.norm(paths[:, 0] @ src.Q), 0, atol=1e-14)
        M = src.gram(self.d)
        probs = np.einsum("io,jo,ij->o", paths, paths, (src.Q @ src.Q.T) * M).real / 2
        self.assertAlmostEqual(probs.sum(), 1)
        self.assertGreaterEqual(min(probs), -1e-12)
        self.assertAlmostEqual(
            probs[0],
            self.data["preparations"]["compensated"]["blank"] / self.S,
            places=10,
        )

    def test_source_free_motion(self):
        # Real Maxwell recurrence of every pulse through the first two flight controls.
        f = self.f
        d = self.d.copy()
        E = np.eye(len(f.edges))[:, [4, 19, 38]] * 3
        flux = -f.c.T @ E / 3
        E = f.c @ (flux / f.area[:, None]) / 3
        for _ in range(152):
            np.testing.assert_allclose(2 * f.field @ d.real, E, atol=1e-12)
            flux -= f.c.T @ E / 3
            E += f.c @ (flux / f.area[:, None]) / 3
            d *= f.phase[:, None]
        at150 = next(x for x in self.data["packets"] if x[0] == 150)
        self.assertGreater(at150[1] / self.S, 0.99)
        self.assertLess(at150[2] / self.S, 0.021)
        # If the step is held, the detector following the predicted packet
        # sees the backward overlap instead of that of the moving packet.
        self.assertLess(at150[3] / self.S, 0.037)

    def test_decoder_independent_of_source(self):
        # Compute B directly from three coherent overlaps, without timing or signed squares.
        result = listen.decode(self.data)
        self.assertEqual(
            result["measurements"], json.loads(listen.OUT.read_bytes())["measurements"]
        )
        s = self.f.field[82] / np.linalg.norm(self.f.field[82])
        d = self.d * s[:, None]
        for tag, L in [
            ("compensated", src.Q),
            ("marked", src.Q),
            ("raw", np.exp(-1j * self.angle[:, None]) * src.Q),
        ]:
            M, R, z = src.prepare(self.d, L, tag == "marked")
            B = np.einsum("ir,js,ji,ai,bj->rasb", L, L.conj(), M, d, d.conj()) / z
            spec = np.linalg.eigvalsh(B.reshape(52, 52))
            self.assertGreater(spec.min(), -1e-12)
            trace = spec.sum()
            off = B.copy()
            for i in range(26):
                off[:, i, :, i] = 0
            expected = (
                self.D.conj().ravel() @ off.reshape(52, 52) @ self.D.ravel()
            ).real - trace
            self.assertAlmostEqual(
                trace, result["measurements"][tag]["trace"], places=7
            )
            self.assertAlmostEqual(
                expected, result["measurements"][tag]["witness"], places=7
            )

    def test_controls(self):
        empty = src.detector(self.f, self.d, src.Q, np.array([0]))
        # With no free propagation the square is constant. Every non-DC
        # functional vanishes and a nonnegative excess leaves W ≤ 0.
        self.assertGreaterEqual(empty["moments"][0][0], self.S - 1)
        for field, idx in [("waits", 1), ("phase", 1)]:
            v = self.data[field][idx]
            try:
                self.data[field][idx] = self.data[field][0]
                with self.assertRaises(ValueError):
                    listen.decode(self.data)
            finally:
                self.data[field][idx] = v
        with self.assertRaises(ValueError):
            changed = dict(
                self.data,
                measurements=dict(
                    self.data["measurements"],
                    compensated=self.data["measurements"]["marked"],
                ),
            )
            listen.decode(changed)
