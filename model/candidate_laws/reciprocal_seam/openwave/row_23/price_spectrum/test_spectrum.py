"""Detect a weak changed line, a changed held comparison and a false clock."""

from copy import deepcopy
from functools import lru_cache
import json
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from . import read
from .coverage import rank_mod
from .design import AGES, HERE, HOLD, UNIT, WAITS

cached_geometry = lru_cache(maxsize=1)(read.geometry)


class Spectrum(TestCase):
    def setUp(self):
        self.raw = json.loads((HERE / "records.json").read_bytes())
        shim = patch.object(read, "geometry", cached_geometry)
        shim.start()
        self.addCleanup(shim.stop)

    def test_replay(self):
        target = json.loads((HERE / "comparison.json").read_bytes())
        target.pop("records_sha256")
        actual = json.loads(json.dumps(read.evaluate(self.raw)))
        self.assertEqual(target, actual)
        self.assertTrue(set(HOLD).isdisjoint(n + t for n in WAITS for t in (-1, 0, 1)))
        self.assertEqual(rank_mod([[1, 1], [2, 2]]), 1)
        self.assertEqual(rank_mod([[1, 1], [2, 1]]), 2)

    def test_weakest_line_changes(self):
        # Change the smallest visible residue by 0.01% in one price alone.
        phi, s, D, _, _ = cached_geometry()
        source, j = np.unravel_index(np.argmin(abs(s)), s.shape)
        dy = 1e-4 * s[source, j] * (D[:, j + 1] - np.tan(phi[j] / 2) * D[:, j + 27])
        for t, bank in enumerate(self.raw["banks"][0]["counts"]):
            for bit, row in zip(self.raw["bits"], bank, strict=True):
                row[1] += int(round(UNIT * dy[t] / 3)) * bit[source]
        with self.assertRaisesRegex(ValueError, "line gain"):
            read.evaluate(self.raw)

    def test_held_and_unreported_timing(self):
        bad = deepcopy(self.raw)
        bad["banks"][1]["counts"][AGES.index(HOLD[-1])][0][2] += 10**8
        with self.assertRaisesRegex(ValueError, "held"):
            read.evaluate(bad)
        bad = deepcopy(self.raw)
        for bank, original in zip(bad["banks"], self.raw["banks"], strict=True):
            counts = original["counts"]
            for t in WAITS:
                a, b = [np.array(counts[AGES.index(t + d)]) for d in (-1, 1)]
                bank["counts"][AGES.index(t)] = ((a + b) // 2).tolist()
        with self.assertRaisesRegex(ValueError, "line gain"):
            read.evaluate(bad)

    def test_address(self):
        self.raw["location"][0][5] = 4
        with self.assertRaisesRegex(ValueError, "persistence"):
            read.normalized(self.raw)

    def test_seam_operator(self):
        # Rebuild from the 105-seam operator, with a fresh address subtraction
        # and a least-squares fit, instead of the 27-face spectrum and inverse.
        C, areas, seams, _ = read.calibrate()
        w, v = np.linalg.eigh((C / np.array(areas, float)) @ C.T)
        self.assertEqual(np.count_nonzero(w > 1e-10), 26)
        omega = 2 * np.arcsin(np.sqrt(w[-26:]) / 6)
        T = np.exp(1j * np.outer(WAITS, omega))
        D = np.column_stack((np.ones(len(T)), T.real, T.imag))
        self.assertLess(np.linalg.cond(D), 10)
        for bank in self.raw["banks"]:
            price = np.array(bank["counts"])[:, :, 1] / UNIT
            for j, src in enumerate(seams[:3]):
                moved = np.array(self.raw["bits"])[:, j] == 1
                paid = price[:, moved].mean(axis=1) - price[:, ~moved].mean(axis=1)
                local = 3 * paid / bank["q"]
                fitted, _, rank, _ = np.linalg.lstsq(
                    D, local[[AGES.index(t) for t in WAITS]], rcond=None
                )
                self.assertEqual(rank, 53)
                expected = (
                    v[src, -26:] * v[seams[-1], -26:] * (1 + 1j * np.tan(omega / 2))
                )
                z = (fitted[1:27] - 1j * fitted[27:]) / expected
                self.assertLess(np.max(abs(z - 1)), 3e-9)

    def test_common_screening_with_free_offset(self):
        # Synthetic counterfactual in all three observables. At the end of
        # the band the two endpoints give the least favourable separation.
        phi, s, D, _, _ = cached_geometry()
        x = 2 * (1 - np.cos(phi))
        m = x[-1]
        diff = 4e-6 * (0.5 - m / (m + x))
        static = -s.sum(axis=1) * (-2e-6)
        E = ((D[:, 1:27] - D[:, 27:] * np.tan(phi / 2)) * diff) @ s.T + static
        Q = (D[:, 1:27] * diff) @ s.T + static
        bits = np.array(self.raw["bits"]).T
        for bank in self.raw["banks"]:
            q = bank["q"]
            prices = np.array(bank["counts"])
            correction = np.stack(
                (3 * E @ bits, q / 3 * E @ bits, q / 3 * Q @ bits), axis=-1
            )
            prices += np.rint(UNIT * correction).astype(np.int64)
            bank["counts"] = prices.tolist()
        # The separate fixed-chart test rejects even before the endpoint bound.
        with self.assertRaisesRegex(ValueError, "held or timing"):
            read.evaluate(self.raw)
