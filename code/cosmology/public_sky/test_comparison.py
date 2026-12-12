"""Numerical cross-checks on released data. No simulations or downloads."""

import gzip
import json
from math import fsum, pi
from pathlib import Path
import sys
import unittest

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import distances  # noqa: E402
import polarization  # noqa: E402
import posteriors  # noqa: E402


class PublicComparisons(unittest.TestCase):
    def test_sky_scales_and_area_cancellation(self):
        t = posteriors.targets()
        for p, name in [(t["P"], ""), (t["P_C"], "_C")]:
            vacuum = (299792458 * 3.0856775814913673e22 / (1e5 * 1.616255e-35))**2 * (
                4 * pi / (20 * 4**202 * p))
            self.assertAlmostEqual(vacuum, t["omega_Lambda" + name], 14)
            self.assertAlmostEqual((1 - t["ns" + name]) * vacuum, t["product"], 15)

    def test_independent_posterior_reductions(self):
        j = json.loads((HERE / "results.json").read_text())["posteriors"]
        for name in ("CMB", "joint", "ACT"):
            summary = j["groups"][name]["primary"]
            # Re-read the projected ASCII as scalar rows. Use separate accumulators, no NumPy covariance.
            with gzip.open(HERE / (name + ".txt.gz"), "rt", encoding="ascii") as fp:
                data = [line.split()[:5] for line in fp]
            totals = [0] * 5
            for row in data:
                totals[int(row[0])] += 1
            seen, triples = [0] * 5, []
            for chain, weight, ns, h, de in data:
                k = int(chain)
                seen[k] += 1
                if name == "ACT" and seen[k] <= totals[k] // 2:
                    continue
                triples.append((int(float(weight)), float(ns), float(h)**2 * float(de) / 10000))
            n = sum(w for w, _, _ in triples)
            a = fsum(w * ns for w, ns, _ in triples) / n
            b = fsum(w * v for w, _, v in triples) / n
            xy = fsum(w * (ns - a)*(v - b) for w, ns, v in triples) / n
            v_sd = (fsum(w * (v - b)**2 for w, _, v in triples) / n)**.5
            self.assertEqual(summary["weight"], n)
            self.assertAlmostEqual(a, summary["ns"]["mean"], 12)
            self.assertAlmostEqual(b, summary["omega_Lambda"]["mean"], 12)
            self.assertAlmostEqual(v_sd, summary["omega_Lambda"]["sd"], 12)
            self.assertAlmostEqual(xy, summary["covariance"][0][1], 12)
            self.assertAlmostEqual(((1 - a)*b - xy) / j["target"]["product"],
                                   summary["product_ratio"]["mean"], 12)

    def test_planck_gain_and_sign(self):
        ell, _, _, y, c, templates, _ = polarization.data()
        n = len(ell)
        for m in templates.values():
            score, (pred, v) = polarization.predict(c, y, m, n)
            # Independent precision-block conditional via the inverse joint covariance.
            p = np.linalg.inv(c)
            cond = np.linalg.inv(p[-n:, -n:])
            shift = -cond @ p[-n:, :-n]
            residual = y - score["gain"]*m
            np.testing.assert_allclose(pred, score["gain"]*m[-n:] + shift @ residual[:-n], atol=1e-9)
            slope = m[-n:] - shift @ m[:-n]
            np.testing.assert_allclose(v, cond + score["gain_sd"]**2*np.outer(slope, slope), atol=1e-9)
            scores = score["conditional_TE"]
            self.assertLess(scores["as_published"], scores["no_cross"])
            self.assertLess(scores["no_cross"], scores["reversed"])
        self.assertEqual(n, 155)

    def test_distances(self):
        j = distances.analyse()
        self.assertLess(j["joint_chi2_audit"]["max_abs"], .001)
        drawn = np.vstack(posteriors.chains("joint"))
        x = drawn[:, 4]*(drawn[:, 3]/100)**2
        mu, sd = posteriors.moments(x, drawn[:, 1])
        self.assertLess(abs(j["all_distances"]["omega_Lambda_mean_sd"][0] - mu), .1 * sd)
        a = j["fixed_dust_comparison"]
        self.assertAlmostEqual(a["reference"]["free_ruler_chi2"], a["screen"]["free_ruler_chi2"], 9)
        self.assertGreater(a["screen"]["fixed_chi2"], a["reference"]["fixed_chi2"])


if __name__ == "__main__":
    unittest.main()
