"""Adversarial, source and cross-row checks for the four-wait count."""

import json
import math
import unittest

import numpy as np
from scipy.linalg import polar

from . import count as c, measure as m, prices

R = json.loads(m.RECORD.read_bytes())
RESULT = json.loads((c.HERE / "result.json").read_bytes())


class Count(unittest.TestCase):
    def test_calibration(self):
        f, d, _, meta = m.src.source(None)
        j = [i["seam"] for i in meta["pairs"]]
        self.assertEqual(m.layout(f, j)["ranks"], [26, 26, 25, 22, 18, 12, 7, 1])
        self.assertEqual(R["calibration"], m.sharp(f, j, meta["extra"]))
        phi, W, U = c.calibrate(R["calibration"]["differences"])
        scale = m.H / m.K
        transform = (W @ f.field[m.SENSORS, ::-1]) * np.sqrt(scale)
        signs = np.diag(np.sign(np.diag(transform)))
        np.testing.assert_allclose(transform, signs, atol=2e-11)
        np.testing.assert_allclose(phi, -np.angle(f.phase[::-1]), atol=1e-12)
        np.testing.assert_allclose(U, signs @ polar(d[::-1] @ c.Q)[0], atol=2e-11)
        with self.assertRaises(ValueError):
            c.calibrate(np.array(R["calibration"]["differences"])[:, :-1, :])

    def test_control(self):
        self.assertEqual(c.run(R), RESULT)
        for name, expected in [("registered", 1 / 54), ("changed", 1 / 81)]:
            b = RESULT["banks"][name]
            self.assertAlmostEqual(b["scale"], expected, 9)
            lo, hi = b["positive"]
            self.assertTrue(lo < expected < hi < expected + 4 * math.pi / 9)
            with self.assertRaises(ValueError):
                c.select(np.array([0.5, 1]), (lo, hi))
            with self.assertRaises(ValueError):
                c.select(
                    np.array(R["banks"][name]["blank"]) / R["unit"], (lo, hi + 1.5)
                )
            for row in b["records"]:
                if row["packet"] == "forward" and row["input"] == "corrected":
                    self.assertGreater(row["without_bridge"], 0.7006)
                    self.assertGreater(row["lower"], 0.9723)
                else:
                    self.assertLess(row["upper"], 0.811)

    def test_nonvacuum(self):
        # Independent thermal occupations and a common displacement on all 26 lines.
        # Polarized reference in the +Y direction. No stationarity of the displacement.
        scale = 0.027
        phi, W, U = c.calibrate(R["calibration"]["differences"])
        inv = np.linalg.inv(W) / np.sqrt(scale)
        weights, _ = c.demix(phi)
        thermal = np.arange(26) / 100
        d = (np.arange(26) + 0.3j) / 70
        products = []
        for k in range(4):
            wave = 2 * inv @ (np.exp(-1j * phi * k) * d).real
            square = (inv * (1 + 2 * thermal)) @ inv.T + np.outer(wave, wave)
            products.append(square[c.TRI][:, None] * [1, 0, 1, 0])
        centre, error, _ = c.infer(c.dual(W, weights, U), np.array(products))
        field = np.diag(thermal) + np.outer(d, d.conj())
        two = U.conj().T @ field @ U
        ref = np.array([1, 1j]) / np.sqrt(2)
        expect = np.array([np.trace(field), np.trace(two), ref @ two @ ref.conj()]).real
        np.testing.assert_allclose(
            centre * scale - [13, 1, 0.5], expect, atol=1e-10, rtol=0
        )
        self.assertLessEqual(c.estimate(centre, error, scale)["lower"], 0.5)
        with self.assertRaises(ValueError):
            c.positive_interval(centre, error)

    def test_direct(self):
        f, d, angle, _ = m.src.source(None)
        for name, b in RESULT["banks"].items():
            ratio = 1 if name == "registered" else 1.5
            amp = d / np.sqrt(ratio)
            U = polar(amp @ c.Q)[0]
            damped = amp * np.exp(-np.sum(abs(amp) ** 2, axis=0) / 2)
            for row in b["records"]:
                L = (
                    c.Q
                    if row["input"] != "raw"
                    else c.Q * np.exp(-1j * angle[:, None] / ratio)
                )
                marked = row["input"] == "marked"
                norm = m.src.prepare(amp, L, marked)[2]
                z = f.phase[:, None] ** row["start"]
                target = (
                    U * {"forward": z, "reverse": z.conj(), "fixed": 1}[row["packet"]]
                )
                amps = [
                    np.vdot(target, z * damped[:, i, None] * L[i]) for i in range(3)
                ]
                exact = (
                    np.linalg.norm(amps) ** 2 if marked else abs(sum(amps)) ** 2
                ) / (2 * norm)
                self.assertLessEqual(row["lower"], exact)
                self.assertLessEqual(exact, row["upper"])

    def test_prices(self):
        raw = (c.HERE.parents[2] / "row_23/price_spectrum/records.json").read_bytes()
        summary = prices.compare(R, raw)
        self.assertEqual(
            summary, json.loads((c.HERE / "price-check.json").read_bytes())
        )
        for x in summary["rows"]:
            self.assertLess(max(x["errors"]), 3e-12)
            self.assertGreater(min(x["late"]), 0.06)
