"""One archived replay and algebraic tests of the adaptive correction."""
from itertools import product
import json
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np

from . import echo


ROOT = Path(echo.__file__).parent


class EchoTests(unittest.TestCase):
    def test_replay_one_receiver_pair_and_omissions(self):
        ref = json.loads((ROOT / "echo.json").read_text())
        self.assertEqual(len(ref["trials"]), len(echo.counter.FRESH))
        expected = ref["trials"][0]
        result = echo.trial(ROOT / "records" / expected["key"])
        self.assertEqual(result["receipts"], expected["receipts"])
        for k, v in result["sums"].items():
            self.assertAlmostEqual(v, expected["sums"][k], places=9)
        self.assertEqual(result["first"]["source_corners"], [13, 16])
        self.assertEqual(result["first"]["corner"], 5)
        self.assertEqual(ref["totals"]["terminal_odd"]-ref["totals"]["with_next"], 14)
        with patch.object(echo, "CAP", 2):
            short = echo.trial(ROOT / "records" / expected["key"])
        self.assertEqual(short["writes"], 2)
        self.assertEqual(short["windows"], 1)
        self.assertEqual(short["first"], result["first"])

    def test_switch_and_added_noise(self):
        # A coefficient identity on the first archived chart. This draws
        # neither a new trajectory nor a same-noise partner settlement.
        info = json.loads((ROOT / "records/L1-2302/home.json").read_text())
        c = echo.geometry.chart(info["faces"])
        G, m2 = echo.read.matrices(c)
        m = np.sqrt(m2)
        h, s = echo.law.H, echo.law.S
        q = len(c.area)
        active = np.array([64])
        g = G[64]
        d = np.ones(q)
        coef = echo.coefficients(c, G, m2, d)
        H = echo.design(c, G, coef, d, active)
        self.assertFalse(H[c.edges[64]].any())
        self.assertNotEqual(H[5, 0], 0.)
        # Place the rate mean on a trigger at one source endpoint.
        p = np.zeros(q)
        p[c.edges[64, 0]] = np.sqrt(6.)
        results, covariances, raw = [], [], []
        for sign in [-1, 1]:
            r = p + sign*g/2
            d1 = 1 - echo.counter.busy(r)/(2*echo.counter.capacity(c))
            alt = echo.coefficients(c, G, m2, d1)
            x = np.ones(q) + h*d*r
            raw.append(-h/2*(echo.apply(G, coef, x) + echo.apply(G, alt, x)))
            change = tuple(b-a for a, b in zip(coef, alt))
            correction = h/2*echo.reported(G, m, change, G@x, m*x)
            results.append(raw[-1] + correction)
            b = echo.balance(G, m, change, 1/(2*echo.counter.capacity(c)),
                             np.diag(G.T@G).max())
            matrix = np.column_stack((G.T*change[0], np.diag(change[1]/m)))
            covariances.append(b@b.T + h*h/(8*s)*(matrix@matrix.T))
        np.testing.assert_allclose(covariances[0], covariances[1], atol=1e-13)
        self.assertGreater(abs((raw[1][5]-raw[0][5])/2-H[5, 0]), 1e-6)
        np.testing.assert_allclose((results[1][5]-results[0][5])/2, H[5, 0], atol=1e-13)

    def test_unbiased_grouped_sign_score(self):
        # Distinct signs can contribute at the very same receiving corner.
        H = np.array([[1.1, -.7], [0., .8]])
        b = np.array([.3, -2.])
        scores = []
        for pair in product([-1., 1.], repeat=2):
            signs = np.array(pair)
            y = b + H @ signs
            scores.append(echo.sample(H, signs, y, b, y))
        mean = lambda k: np.mean([a[k] for a in scores])
        self.assertAlmostEqual(mean("cross"), np.sum(H**2))
        self.assertAlmostEqual(mean("scale"), np.sum(H**2))
        self.assertAlmostEqual(mean("now_cross"), 0.)
        for row in scores:
            self.assertAlmostEqual(row["v0"]-2*row["v1"]+row["v2"], np.sum((H.T@b)**2))


if __name__ == "__main__":
    unittest.main()
