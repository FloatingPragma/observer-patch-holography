"""Reconstruct the five-source experiment from coloured words and its deposited numbers."""

from fractions import Fraction
import json
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import expm
import sympy as sp


HERE = Path(__file__).resolve().parent
UNIT = 10**12


def colour_word(g, b):
    word = [1]*10
    word[g], word[b] = 2, 3
    return tuple(word)


def controls(words):
    indices = {word: i for i, word in enumerate(words)}
    images = []
    for a in range(10):
        bond = np.zeros((len(words), len(words)), dtype=int)
        b = (a+1) % 10
        for i, word in enumerate(words):
            output = list(word)
            output[a], output[b] = output[b], output[a]
            bond[indices[tuple(output)], i] = 1
        images.append(bond)
    return images


def distance(b, a):
    return np.minimum((b-a) % 10, (a-b) % 10)


class TestEnergyRecord(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        record = json.loads((HERE / "energy_record.json").read_bytes())
        cls.forecast = record["complete_energy"]
        cls.held = record["preparations"]
        cls.words = sorted(colour_word(g, b) for b in range(10) for g in range(10) if g != b)
        cls.eye = np.eye(len(cls.words), dtype=int)
        cls.swaps = controls(cls.words)
        cls.K = sum(cls.eye - swap for swap in cls.swaps)
        cls.U = expm((-1j*record["exposure"]/2)*cls.K)
        cls.blue = np.array([w.index(3) for w in cls.words])
        cls.green = np.array([w.index(2) for w in cls.words])
        cls.source = cls.eye[:, [cls.words.index(colour_word(g, record["blue_launch"]))
                                 for g in record["green_source"]]]
        cls.pair = cls.source[:, [0, 2]]
        cls.real_left = cls.source @ [1, 0, 1, 0, -1]
        cls.real_right = cls.source @ [-1, 0, 1, 0, 1]
        cls.plus_i = cls.pair @ [1, 1j]
        cls.minus_i = cls.pair @ [1, -1j]

    def blue_distribution(self, initial):
        final = self.U @ (initial/np.linalg.norm(initial))
        return np.bincount(self.blue, weights=abs(final)**2, minlength=10)

    def test_entire_energy_spectral_measures_for_both_pairs(self):
        values, modes = np.linalg.eigh(self.K/2)
        distinct = np.split(np.arange(len(values)), np.flatnonzero(np.diff(values)>1e-8)+1)
        self.assertTrue(all(np.ptp(values[block]) < 2e-13 for block in distinct))
        for left, right in ((self.real_left, self.real_right), (self.plus_i, self.minus_i)):
            weights = []
            for v in (left, right):
                amplitudes = modes.T @ (v/np.linalg.norm(v))
                weights.append([sum(abs(amplitudes[block])**2) for block in distinct])
            np.testing.assert_allclose(weights[0], weights[1], rtol=0, atol=3e-14)
            self.assertAlmostEqual(sum(weights[0]), 1)

        # Exact equality of all 90 scalar moments also suffices by Cayley-Hamilton.
        # K is real, so the imaginary cross terms of the two complex sources cancel.
        first, second = self.pair.T
        basis = np.column_stack((self.real_left, self.real_right, first, second))
        current = basis.astype(object)
        for _ in range(90):
            gram = basis.T @ current
            self.assertEqual(gram[0, 0], gram[1, 1])
            self.assertEqual(gram[2, 3], gram[3, 2])
            current = self.K @ current

    def test_all_blue_endpoints_and_range_signs(self):
        left, right, plus, minus = [self.blue_distribution(v) for v in
                                    (self.real_left, self.real_right, self.plus_i, self.minus_i)]
        for detected, key in (
            (left-right, "reflection_left_minus_right_blue_prob_trillionths"),
            (plus-minus, "conjugate_plus_minus_blue_prob_trillionths"),
        ):
            np.testing.assert_allclose(UNIT*detected, self.held[key], atol=.51, rtol=0)
        np.testing.assert_allclose(left, right[(-np.arange(10)) % 10], atol=2e-14, rtol=0)
        scores = [p @ distance(np.arange(10), 4) for p in (plus, minus)]
        for sign, value in zip(("plus", "minus"), scores):
            self.assertLess(abs(UNIT*value-self.held[f"range_to_home_4_{sign}_i_picosteps"]), .51)
        self.assertGreater(scores[0]-scores[1], .05)
        self.assertLess(abs(UNIT*(scores[0]-scores[1])-self.held["sharp_width_picosteps"]), .51)

    def test_full_energy_conditions_for_the_sharp_two_site_width(self):
        columns = self.pair
        moments = []
        for _ in range(6):
            moments.append(self.pair.T @ columns)
            columns = self.K @ columns
        np.testing.assert_array_equal(moments[1], [[4, 0], [0, 4]])
        np.testing.assert_array_equal(moments[2], [[20, 1], [1, 20]])
        np.testing.assert_array_equal(moments[5], [[4298, 960], [960, 4304]])
        self.assertEqual(Fraction(self.held["matched_two_site_energy_mean"]), 2)
        self.assertEqual(Fraction(self.held["matched_two_site_second_moment"]), 5)
        # Equal K^2 fixes real coherence at zero. Equal K^5 then fixes the diagonal
        # to (1/2,1/2). Positivity leaves exactly -1/2 <= Im(rho_35) <= 1/2.
        for phase in (-.5, 0, .5):
            rho = np.array([[.5, 1j*phase], [-1j*phase, .5]])
            for moment in moments:
                self.assertEqual(np.trace(rho @ moment), np.trace(moment)/2)
            self.assertGreaterEqual(np.linalg.eigvalsh(rho)[0], 0)

    def test_physical_two_site_analyzers_and_mixed_state_forecast(self):
        # Route through 4 with a real full exchange. A coherent half exchange
        # on 3--4, followed by undoing the route, measures the sign of Im(rho_35).
        route = self.swaps[4]
        distant_swap = route @ self.swaps[3] @ route
        quarter = route @ expm((-1j*np.pi/4)*(self.eye-self.swaps[3])) @ route
        np.testing.assert_allclose(quarter @ quarter, distant_swap, atol=2e-14, rtol=0)
        green_home = np.diag((self.green == 3).astype(int))
        readers = [green_home, (self.eye-distant_swap)/2, quarter.conj().T @ green_home @ quarter]
        reduced = [self.pair.T @ reader @ self.pair for reader in readers]
        # Opening plus i must give a dark home; minus i must give a bright home.
        for v, expected in ((self.plus_i, 0), (self.minus_i, 1)):
            physical = quarter @ (v/np.sqrt(2))
            self.assertAlmostEqual(sum(abs(physical[self.green == 3])**2), expected)
        rho = np.array([[1/3, 1/6-1j/4], [1/6+1j/4, 2/3]])
        self.assertGreater(min(np.linalg.eigvalsh(rho)), 0)
        sensors = [np.trace(rho @ x).real for x in reduced]
        np.testing.assert_allclose(sensors, [float(Fraction(p)) for p in
                                            self.held["source_pointer_probabilities"]], atol=4e-15, rtol=0)
        terminal = self.U @ self.pair
        range_effect = terminal.conj().T @ (terminal*distance(self.blue, 4)[:, None])
        forecast = np.trace(rho @ range_effect).real
        self.assertLess(abs(UNIT*forecast-self.held["predicted_mixed_range_picosteps"]), .51)
        gain = abs(range_effect[0, 0]-range_effect[1, 1]) + 2*(
            abs(range_effect[0, 1].real) + abs(range_effect[0, 1].imag))
        self.assertEqual(int(np.ceil(gain*1000)), self.held["local_probability_error_gain_ceiling_thousandths"])

    def test_polynomial_on_all_real_sources_and_failure_on_complex_pair(self):
        # Verify the polynomial as a full compressed matrix, keeping all
        # coefficients rational to avoid cancellation across powers of K.
        coeff = list(map(sp.Rational, self.forecast["polynomial_in_twice_energy"]))
        columns = self.source
        forecast = sp.zeros(5)
        coordinates = []
        representatives = [(a, b) for a in range(5) for b in range(a, 5)
                           if (a, b) <= (4-b, 4-a)]
        for coefficient in coeff:
            moment = sp.Matrix((self.source.T @ columns).tolist())
            forecast += coefficient * moment
            coordinates.append([moment[a, b] for a, b in representatives])
            columns = self.K @ columns
        self.assertEqual(len(representatives), 9)
        self.assertEqual(sp.Matrix(coordinates).det(), self.forecast["coordinate_determinant"])
        prop = self.U @ self.source
        range_effect = prop.conj().T @ (prop*distance(self.blue, 0)[:, None])
        error = float(np.linalg.norm(np.array(forecast, dtype=float)-range_effect.real, 2))
        self.assertLess(UNIT*error, self.forecast["prediction_error_picosteps"])
        # A nonzero imaginary matrix element is operational: the same energy
        # law produces two different terminal *reflection-even* hop radii.
        predicted_both = float((forecast[0, 0]+forecast[2, 2])/2)
        measured = [self.blue_distribution(v) @ distance(np.arange(10), 0)
                    for v in (self.plus_i, self.minus_i)]
        self.assertGreater(measured[1]-measured[0], .04788)
        self.assertLess(measured[0], predicted_both-.02394)
        self.assertGreater(measured[1], predicted_both+.02394)
        x = sp.symbols("x")
        polynomial = sp.Poly(sum(c*x**n for n, c in enumerate(coeff)), x)
        for offset, sign in ((self.forecast["polynomial_min_floor"], 1),
                             (self.forecast["polynomial_max_ceil"], -1)):
            positive = sign*(polynomial-offset)
            self.assertGreater(positive.eval(0), 0)
            self.assertEqual(positive.count_roots(0, 8), 0)


if __name__ == "__main__":
    unittest.main()
