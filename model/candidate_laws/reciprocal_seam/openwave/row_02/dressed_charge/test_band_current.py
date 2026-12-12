"""Cross-check the drift reader from link projectors and local cut probabilities."""

from math import asin, cos, hypot, log, pi, sin, sqrt
import unittest

import numpy as np
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    alternating_source as source,
    band_current as band,
)


def raw_operators():
    """Construct every column from the dressed exchange, including the end sites."""
    path, arms = source.source()
    edges = source.links(path, arms)
    word = source.preparation(path, arms)
    word.update(dict.fromkeys(path, source.U))
    n = len(path)
    kinetic = np.zeros((n, n))
    field = np.zeros(n)
    for k, site in enumerate(path):
        labels = {**word, site: source.L}
        f = source.field(edges, labels)
        field[k] = sum(x*x for x in f.values())/36
        for j, (a, b) in enumerate(edges[:n-1]):
            term = swap_term(labels[a], labels[b], f[a, b])
            new = {**labels, a: term.left, b: term.right}
            if source.field(edges, new) != {**f, (a, b): term.flux}:
                raise ValueError("A field elsewhere recorded which path")
            other = j+1 if k == j else j if k == j+1 else k
            if new[path[other]] != source.L:
                raise ValueError("The charged lower did not follow the exchange")
            kinetic[k, k] += .5
            kinetic[other, k] -= .5
    return kinetic, np.diag(field)


class BandCurrentTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.kinetic, cls.field = raw_operators()

    def test_preparation_and_cubic_drift(self):
        for gain in (1, .5):
            H = gain*self.kinetic + self.field
            X = np.diag(band.INDEX)
            for sign in (-1, 1):
                start, ideal = band.booked_doublet(sign), band.doublet(sign)
                for wave in (start, band.booked_doublet(sign, 0)):
                    self.assertAlmostEqual(np.linalg.norm(wave), 1)
                    np.testing.assert_allclose(wave, ideal*sqrt(2)*wave[32], atol=2e-15, rtol=0)
                op = X
                for expected in (0, 0, sign*gain**2/24):
                    op = 1j*(H @ op - op @ H)
                    self.assertAlmostEqual(np.vdot(start, op @ start), expected)
                for records in (3, 6, 12):
                    out = expm_multiply(-1j*records/3*H, start)
                    np.testing.assert_allclose(abs(out)**2, band.release(start, gain, records),
                                               atol=2e-13, rtol=0)
                    measured = band.drift(start, gain, records)
                    self.assertAlmostEqual(measured, sign*band.response(1/24, gain, records/3))
        self.assertLess(band.boundary(start, 1, 4), 6e-18)

    def test_signed_controls(self):
        for sign in (-1, 1):
            self.assertAlmostEqual(band.fit(band.drift(band.doublet(sign), 1, 6)), sign/24)
        # A recorded launch alternative destroys the signed mean.
        for j in (32, 34):
            self.assertAlmostEqual(band.drift(np.eye(band.SIZE)[j], 1, 6), 0)
        data = band.signed_trial()
        lo, hi = data["inferred"]
        self.assertTrue(.040 < lo < 1/24 < hi < .044)
        for row in data["held"]:
            self.assertLess(abs(row["prediction"]-row["observed"]),
                            row["prediction_radius"]+row["radius"])
            self.assertGreater(abs(row["observed"]), row["radius"])

    def test_packet_current_against_commutator(self):
        X = np.diag(band.INDEX)
        for gain in (1, .5):
            H = gain*self.kinetic + self.field
            current = 1j*(H @ X-X @ H)
            for q in (1/384, pi/6, pi/3, -pi/6):
                for label in (-1, 1):
                    launch = band.packet(q, label, gain, 1/24)
                    reading = band.current(launch, gain, 1/24)
                    self.assertAlmostEqual(reading["q"], q)
                    self.assertAlmostEqual(reading["overlap"], cos(pi/17))
                    self.assertAlmostEqual(reading["raw_velocity"],
                                           np.vdot(launch, current @ launch))
                    energy = label*hypot(1/24, gain*sin(q))
                    self.assertAlmostEqual(reading["centered"], energy)
                    self.assertAlmostEqual(reading["velocity"], gain**2*sin(q)*cos(q)/energy)
                    target = band.forecast(launch, gain, 4, 1/24)
                    out = expm_multiply(-4j*H, launch)
                    # Integrate the net crossing of each measured cut.
                    cuts = np.cumsum(abs(launch)**2-abs(out)**2)[:-1]
                    self.assertLess(abs(cuts.sum()/4-target["predicted"]),
                                    target["end_error"]+1e-12)

    def test_finite_carriers_and_time_averages(self):
        epsilon = sqrt(2*log(44/.01)/2**20)
        err = (2+3*sqrt(2)+1/8)*epsilon
        self.assertLess(err, .026)
        self.assertLess(asin(3*sqrt(2)*epsilon/(2*cos(pi/17)))/2, .005)
        for gain in (1, .5):
            slow, first, second, reversed_q, lower = band.packet_trial(gain)
            self.assertGreater(first["upper_weight"], .997)
            self.assertGreater(second["upper_weight"], .997)
            levels = np.linalg.eigvalsh(gain*self.kinetic + self.field)
            center = self.field.diagonal().mean()+gain
            for row, r in ((first, 11), (second, 22)):
                self.assertAlmostEqual(row["centered"], levels[33+r]-center)
            self.assertGreater(second["centered"]-first["centered"], 4*err)
            self.assertGreater(first["velocity"]-second["velocity"], 4*err)
            for name in ("velocity", "raw_velocity", "measured"):
                self.assertGreater(first[name], second[name])
                self.assertLess(reversed_q[name], 0)
                self.assertLess(lower[name], 0)
            for row in (slow, first, second, reversed_q, lower):
                self.assertLess(row["end_error"], 6.1e-6)
                self.assertLess(abs(row["measured"]-row["predicted"]), row["end_error"])
            self.assertGreater(abs(slow["group"]-slow["measured"]), .004)
            self.assertLess(slow["upper_weight"], .89)
            self.assertAlmostEqual(slow["q"]/slow["velocity"], 1/(24*gain**2), delta=.0001)


if __name__ == "__main__":
    unittest.main()
