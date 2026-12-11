import unittest

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.energy_flow import sharp_lines
from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.energy_flow.test_measure import guide_energy


Q = sp.Rational


class SharpLines(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = sharp_lines.run()

    def test_summed_transition_strengths_against_site_space_square(self):
        # Directly apply the full energy-current matrix to each standing wave.
        # This bypasses spectral filtering, probe normalization and polarization.
        h, b = guide_energy()
        x = sp.diag(*range(6))
        vectors = {0: [1]*6, 2: [1, 0, -1, -1, 0, 1],
                   3: [1, -1, -1, 1, 1, -1], 4: [1, -2, 1, 1, -2, 1]}
        M = sharp_lines.M
        for name, shift in (("holder", sp.zeros(6)), ("midpoint", sp.diag(24, 0, 0, 0, 0, -24))):
            d = M*x + b + shift
            commutator = h*d - d*h
            for k, entries in vectors.items():
                u = sp.Matrix(entries)
                self.assertEqual(h*u, sharp_lines.GAPS[k]*u)
                action = commutator*u
                direct = sp.Poly(action.dot(action)/u.dot(u), M)
                readings = self.data["panels"][name]["lines"][k]
                self.assertEqual(readings["squared_current_coefficients"], direct.all_coeffs())
                for j, refused in enumerate(readings["refused"]):
                    self.assertEqual(sp.simplify(sum(row[j] for row in readings["spectral_ports"])
                                                 + refused), 1)

    def test_positive_training_roots_and_held_line(self):
        holder = self.data["panels"]["holder"]["shell"]
        self.assertEqual(holder["training_polynomial"], [24, 17, 0, 1])
        self.assertEqual(holder["positive_training_fits"], [])
        mid = self.data["panels"]["midpoint"]["shell"]
        self.assertEqual(mid["training_polynomial"], [24, -559, 1680, 2113])
        self.assertEqual(mid["held_polynomial"], [64, -1259, 2865, 5769])
        self.assertEqual(mid["gcd"], [1])
        self.assertEqual(len(mid["positive_training_fits"]), 2)
        for fit, left, right in zip(mid["positive_training_fits"], [4, 19], [5, 20]):
            lo, hi = map(Q, fit["rest_interval"])
            self.assertTrue(left < lo <= hi < right)

    def test_invalid_probe_on_an_unprepared_line(self):
        h, _ = guide_energy()
        modes = sharp_lines.spectral_vectors(h)
        # This probe gives zero success on every prepared line and success
        # weight four on omitted line 1. The filter must exist on both.
        u = modes[1]
        self.assertNotIn(1, sharp_lines.INPUTS)
        bad_probe = (2 * sharp_lines.PROBE_SCALE / u.dot(u) * u * u.T).applyfunc(sp.simplify)
        for k in sharp_lines.INPUTS:
            self.assertEqual(sp.expand(u.dot(modes[k])), 0)
        with self.assertRaises(AssertionError):
            sharp_lines.observe(modes, sp.zeros(6), bad_probe)

    def test_ground_line_aperture(self):
        # Every exchange and its local energy moment annihilate the uniform
        # line. The gradient of the bounded position has two endpoint terms.
        for n in (3, 6, 9):
            x = sp.diag(*range(n))
            u = sp.ones(n, 1)
            graph = sp.zeros(n)
            for j in range(n-1):
                graph[j, j] += Q(1, 2)
                graph[j+1, j+1] += Q(1, 2)
                graph[j, j+1] = graph[j+1, j] = -Q(1, 2)
            end = (graph*x-x*graph)*u
            self.assertEqual(list(end), [-Q(1, 2)] + [0]*(n-2) + [Q(1, 2)])
            self.assertEqual(end.dot(end)/u.dot(u), Q(1, 2*n))
        self.assertEqual(self.data["panels"]["holder"]["lines"][0]["squared_current_coefficients"],
                         [Q(1, 12), 0, 0])

    def test_relativistic_mixtures_pass_second_moment(self):
        M, c = sp.Integer(2), Q(3, 2)
        # Sharp rest, both signs of a second line, and a third energy line.
        gaps = [sp.S.Zero, Q(1, 2), Q(1, 2), Q(4, 3)]
        momenta = [0, 1, -1, Q(16, 9)]
        for w, p in zip(gaps, momenta):
            self.assertEqual((c**2*p)**2, c**2*w*(2*M+w))
        for weights in ([0, Q(1, 2), Q(1, 2), 0], [Q(1, 3), Q(1, 6), Q(1, 6), Q(1, 3)]):
            mean_w = sum(z*w for z, w in zip(weights, gaps))
            mean_w2 = sum(z*w**2 for z, w in zip(weights, gaps))
            mean_flux = sum(z*c**2*p for z, p in zip(weights, momenta))
            mean_flux2 = sum(z*(c**2*p)**2 for z, p in zip(weights, momenta))
            self.assertEqual(mean_flux2, c**2*(mean_w2 + 2*M*mean_w))
            self.assertNotEqual(mean_flux**2, c**2*mean_w*(2*M+mean_w))


if __name__ == "__main__":
    unittest.main()
