"""Explicit electric and face updates and a separate one-triple fit."""

import unittest
import json
import numpy as np
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam.openwave.row_14.common_response import (
    study as a,
)


class Test(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.f, _ = a.c.launch.complete()
        cls.r = json.loads((a.HERE / "result.json").read_bytes())

    def test_receipt(self):
        self.assertEqual(json.loads(json.dumps(a.run())), self.r)

    def direct(self, path):
        # Ten unit basis impulses. Reverse on the next visit to each link.
        f = self.f
        E = np.zeros((105, 10))
        B = np.zeros((27, 10))
        for j in range(20):
            i = abs(j - 9) if j < 10 else j - 10
            u, v = path[i : i + 2]
            k = f.edges.index(tuple(sorted((u, v))))
            E[k, i] += (1 if u < v else -1) * (-1 if j < 10 else 1)
            B -= f.c.T @ E / (3 * f.area[:, None])
            E += f.c @ B / 3
        # Complete quadratic and separate mode occupations.
        price = E.T @ E + B.T @ (f.area[:, None] * B) - E.T @ f.c @ B / 3
        C = f.c
        k, U = eigh(C.T @ C, np.diag(f.area))
        k = k[1:]
        U = U[:, 1:]
        x = (U.T @ C.T @ E) / k[:, None]
        p = U.T @ (f.area[:, None] * B)
        modes = np.sqrt(k * (1 - k / 36))
        corrected = p - k[:, None] * x / 6
        occ = (corrected + 1j * modes[:, None] * x) / np.sqrt(36 * modes[:, None])
        np.testing.assert_allclose(
            price / 18 + (price.T - price) / 36,
            (occ.conj().T @ (2 * modes[:, None] * occ)).real,
            atol=1e-12,
        )
        return price / 18, occ

    def test_work_and_projection(self):
        # Design columns for all nine possible slot labels plus the intercept.
        masks = np.array(a.c.MASKS)
        x = np.column_stack(
            [np.ones(27), *(masks[:, g] == z for g in range(3) for z in range(3))]
        )
        residual = np.eye(27) - x @ np.linalg.pinv(x)
        for row in self.r["examples"]:
            H, occ = self.direct(row["path"])
            for p in (0, 1):
                q = a.c.records(p)[:, :10]
                prices = ((q @ H) * q).sum(axis=1)
                noise = (prices.reshape(-1, 27) @ residual).ravel()
                for d in row["readings"]:
                    w = np.array(list(a.c.weight(d["duty_x2"]).values()), float)
                    self.assertLess(abs(prices @ w - d["mean_N_P"][p] / 1e9), 1.1e-9)
                    self.assertLess(
                        abs(np.sqrt(noise**2 @ w) - d["residual_rms_N_P"][p] / 1e9),
                        1.1e-9,
                    )
                if row is self.r["examples"][0]:
                    z = self.r["binary"]
                    probs = np.exp(-np.sum(abs(q[z["indices"]] @ occ.T) ** 2, axis=1))
                    np.testing.assert_allclose(
                        probs,
                        np.array(z["quiet_N_P_x1e10"][p]) / 1e10,
                        rtol=0,
                        atol=6e-11,
                    )

    def test_no_mixed_control(self):
        # Independently randomized intervals from the earlier calibration.
        coeff = a.rr.schedule(*a.rr.chart(self.f))
        p = np.array([x / sum(coeff) for x in coeff])
        turn = self.f.phase[:, None] ** np.arange(1, 121) @ p
        self.assertLess(np.max(abs(turn)), 1e-12)
        f = self.f
        path = a.PATHS[0]
        e = [f.edges.index(tuple(sorted(e))) for e in zip(path, path[1:])]
        single = np.sum(abs(f.write[:, e]) ** 2 * (2 * f.nu[:, None]), axis=0)
        for p in [0, 1]:
            q = a.c.records(p)[:, :10]
            mean = (2 * q * q @ single).reshape(-1, 3, 3, 3)
            for i, j in a.PAIRS:
                cross = np.diff(np.diff(mean, axis=i + 1), axis=j + 1)
                self.assertLess(abs(cross).max(), 1e-12)
