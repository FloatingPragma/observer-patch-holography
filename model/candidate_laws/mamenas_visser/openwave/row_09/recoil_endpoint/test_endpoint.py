from itertools import product
import json
from pathlib import Path
import unittest

import numpy as np

from . import chart, experiment as ex, verify

HERE = Path(__file__).resolve().parent


class RecoilEndpointTests(unittest.TestCase):
    def test_full_native_two_owner_donor_only_herald(self):
        rays, _, kraus, ratio = ex.native()
        g, e, f = rays.T
        eg, fg, ge = (np.kron(a, b) for a, b in ((e, g), (f, g), (g, e)))
        v = np.array([0.3 + 0.4j, np.sqrt(0.75)])
        before = v[0] * np.outer(eg, fg) + v[1] * np.outer(fg, eg)
        # The observer reads only the donor subspace. With one g and one f
        # it accepts unrestricted (six-dimensional) outputs in each collector.
        maskg = np.kron(np.outer(g, g.conj()), np.eye(6))
        maskf = np.kron(np.outer(f, f.conj()), np.eye(6))
        for a, b in product(range(2), repeat=2):
            after = kraus[a] @ before @ kraus[b].T
            selected = maskg @ after @ maskf.T + maskf @ after @ maskg.T
            self.assertAlmostEqual(np.linalg.norm(selected) ** 2, 1 / 16, places=13)
            predicted = v[0] * ratio[a] * np.outer(ge, fg) + v[1] * ratio[b] * np.outer(
                fg, ge
            )
            normalized = selected.ravel() * 4
            self.assertAlmostEqual(
                abs(np.vdot(predicted.ravel(), normalized)), 1, places=13
            )
        cold = np.outer(np.kron(g, g), fg)
        selected_probability = 0.0
        for a, b in product(range(2), repeat=2):
            after = kraus[a] @ cold @ kraus[b].T
            selected = maskg @ after @ maskf.T + maskf @ after @ maskg.T
            selected_probability += np.linalg.norm(selected) ** 2
            self.assertAlmostEqual(
                abs(np.vdot(cold, selected)) ** 2,
                np.linalg.norm(selected) ** 2,
                places=13,
            )
        self.assertAlmostEqual(selected_probability, 0.5, places=13)

    def test_fourier_kernel_by_two_separate_material_measurements(self):
        _, _, _, ratio = ex.native()
        n = 5
        read = 0.88
        source = ex.wave(n, -1)
        D = np.column_stack([ex.wave(n, j) for j in range(n)])
        for tape in product(range(2), repeat=n):
            frames = np.where(tape, -np.exp(-1j * read), 1)
            v = source * ratio[list(tape)] * frames
            both = D.conj().T @ np.diag(v) @ D.conj()
            np.testing.assert_allclose(
                abs(both) ** 2,
                ex.recoil(n, tape, source, ratio, read, "coherent"),
                atol=2e-15,
            )

    def test_counts_and_frozen_authorities(self):
        from hashlib import sha256

        r = json.loads((HERE / "results.json").read_text())
        verify.check(r)
        for f, checksum in r["sources"].items():
            self.assertEqual(
                sha256((HERE.parents[5] / f).read_bytes()).hexdigest(), checksum
            )
        joins = chart.calculate()
        self.assertEqual(joins, json.loads((HERE / "chart.json").read_text()))
        for lab in joins["labs"].values():
            self.assertGreater(lab["one_index_pc_per_source_rung"][0], 3.12)
            self.assertLess(lab["upper_m2_in_rung_squared_under_transfer"], -8.7)
