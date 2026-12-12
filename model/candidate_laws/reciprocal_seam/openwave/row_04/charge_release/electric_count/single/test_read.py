"""Independent wavefunction integration, erased outcomes and sharpness controls."""

import json
import unittest

import numpy as np
from scipy.linalg import polar
from scipy.special import ndtri
from scipy.stats import qmc

from .. import measure as m
from . import predict as p
from .predict import c

BANK = json.loads((p.HERE / "guesses.json").read_bytes())


class Single(unittest.TestCase):
    def test_design(self):
        self.assertEqual(BANK, p.run(None))
        for b in BANK["records"]:
            data = b["results"]["corrected"]
            direct = data["all"]["minimum"]
            bound = b["bounds"]["any_axis"]
            self.assertGreater(direct, bound)
            if b["start"]:
                self.assertGreater(bound, 0.574)
                self.assertGreater(direct, 0.7316)
            else:
                self.assertLess(bound, 0.5)
        controls = BANK["records"][1]["results"]
        self.assertLess(controls["marked"]["all"]["maximum"], 0.503)
        self.assertGreater(controls["raw"]["all"]["minimum"], 0.69)
        self.assertLess(controls["raw"]["all"]["maximum"], 0.701)

    def test_scale_and_axis(self):
        r = json.loads(m.RECORD.read_bytes())
        phi, W, U = c.calibrate(r["calibration"]["differences"])
        a, h = p.analyzer(phi, W, U, 150)
        rng = np.random.default_rng(34711)
        for _ in range(40):
            data = rng.normal(size=26)
            direction = rng.normal(size=3)
            direction /= np.linalg.norm(direction)
            axis = np.einsum("i,ijk->jk", direction, c.PAULI[1:])
            sign = p.guess(a, axis, data)
            self.assertEqual(sign, p.guess(a, axis, -5 * data))
            self.assertEqual(sign, -p.guess(a, -axis, data))
            A = p.sign_matrix(axis)
            np.testing.assert_allclose(A @ A, np.eye(4), atol=1e-12)
            score = 0.5 + np.trace(A @ h @ A @ h) / 16
            self.assertGreater(score, 0.73413)
            z = (rng.normal(size=4) + 1j * rng.normal(size=4)) * 0.03
            self.assertLess(
                abs(p.positive(z, axis)[0] + p.positive(z, -axis)[0] - 1), 1e-12
            )

    def test_direct(self):
        # Integrate four vacuum coordinates without complex continuation.
        f, d, phase, _ = m.src.source(None)
        x = ndtri(qmc.Sobol(4, scramble=True, seed=746).random_base2(16))
        target = polar(d @ c.Q)[0]
        signs = {
            k: np.einsum("bi,ij,bj->b", x, p.sign_matrix(j), x) > 0
            for k, j in zip("XYZ", c.PAULI[1:])
        }
        for row in BANK["records"]:
            turn = f.phase[:, None] ** row["start"]
            u = turn * target
            v = polar(np.column_stack([u.real, u.imag]))[0]
            amp = v.T @ (turn * d)
            rest = turn * d - v @ amp
            wave = np.exp(x @ amp - 0.5 * np.sum(abs(amp) ** 2 + amp**2, axis=0))
            for kind, data in row["results"].items():
                L = c.Q * np.exp(-1j * phase[:, None]) if kind == "raw" else c.Q
                M = np.eye(3) if kind == "marked" else m.src.gram(rest)
                z = m.src.prepare(d, L, kind == "marked")[2]
                for label, axis in zip("XYZ", c.PAULI[1:]):
                    T = 0.5 * (np.eye(2) + axis.T)
                    signs_positive = signs[label]
                    win = 0.0
                    for flag, op in (
                        (signs_positive, T),
                        (~signs_positive, np.eye(2) - T),
                    ):
                        g = wave[flag].conj().T @ wave[flag] / len(wave)
                        win += np.trace(op @ (L.conj().T @ (g * M) @ L).T).real / z
                    self.assertLess(
                        abs(win - data[label]["success"]),
                        0.004,
                        (row["start"], label, kind),
                    )

    def test_sharp(self):
        for f in [0, 0.3, 0.75, 0.944686, 1]:
            q = f / (1 + f)
            self.assertAlmostEqual(
                (np.sqrt(q * f) + np.sqrt(1 - q)) ** 2 / 2, (1 + f) / 2
            )
