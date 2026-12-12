"""Cross-check the bridge instruments on both complete sparse field graphs."""

from itertools import product
from math import hypot
import unittest

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import factorized

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term,
)
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import balanced_arm as arm


def electric_meter(edges):
    """Minimum field on the actual graph with one grounded owner per component."""
    i, j = np.asarray(edges).T
    k = np.arange(len(edges))
    incidence = sparse.csc_matrix((np.r_[np.ones(len(k)), -np.ones(len(k))],
                                   (np.r_[i, j], np.r_[k, k])), shape=(5120, len(k)))
    lap = incidence @ incidence.T
    _, groups = connected_components(lap, directed=False)
    keep = np.ones(5120, dtype=bool)
    keep[np.unique(groups, return_index=True)[1]] = False
    solve = factorized(lap[keep][:, keep].tocsc())
    gradient = incidence[keep].T

    def energy(stocks):
        q = np.zeros(5120)
        for v, label in stocks.items():
            q[v] = CHARGE_THIRDS[label]
        field = gradient @ solve(q[keep])
        np.testing.assert_allclose(incidence @ field, q, atol=1e-10, rtol=0)
        return field @ field / 36

    return energy


def deposit(words):
    return {v: label for sites, word in zip(arm.FIXTURES, words, strict=True)
            for v, label in zip(sites, word+(1, 2, 3, 1, 2, 3), strict=True)}


class BalancedArmTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        edges, cls.launches = arm.archive()
        cls.kept = arm.aperture(edges)
        cls.certificates = arm.controls(edges, cls.kept)
        cls.full = staticmethod(electric_meter(edges))
        cls.meter = staticmethod(electric_meter(cls.kept))

    def test_strict_to_held(self):
        for sites, a, b in zip(arm.FIXTURES, self.launches[::2][:2],
                               self.launches[1::2][:2], strict=True):
            initial = (arm.U, *(3*n for n in a[2:4]+b[2:4]))
            edges = [(sites[i], sites[j]) for i, j in arm.TREE]
            field = ElectricField(edges, dict(zip(edges, arm.flux(initial), strict=True)))
            labels = list(initial)
            for index in (1, 6, 6, 5, 0):
                i, j = arm.TREE[index]
                x, y = edges[index]
                old = field.read(x, y)
                if labels[i] in (0, 6):
                    terms = repair_terms(labels[i], labels[j], old)
                    term = next(z for z in terms if (z.left, z.right) == (arm.U, arm.L))
                else:
                    term = swap_term(labels[i], labels[j], old)
                field.apply_term(x, y, term)
                labels[i], labels[j] = term.left, term.right
                field.step()
                self.assertEqual([field.read(*e) for e in edges], list(arm.flux(tuple(labels))))
                for s, w in zip(sites, labels+[1, 2, 3, 1, 2, 3], strict=True):
                    self.assertEqual(field.divergence()[s], CHARGE_THIRDS[w])
            self.assertEqual(tuple(labels), arm.S)
            for i, j in ((1, 2), (3, 4)):
                t, = repair_terms(labels[i], labels[j])
                self.assertIsNone(t.collar)
                self.assertEqual(t.flux, 0)

    def test_two_fixtures_and_crossed_returns(self):
        opposed = (4, 4, 4, 5, 5)
        for meter, origin in ((self.full, False), (self.meter, True)):
            a, b, c, d = [meter(deposit(w)) for w in product((arm.S, opposed), repeat=2)]
            if origin:
                np.testing.assert_allclose([a, b, c, d], np.array([92, 110, 110, 128])/36)
            else:
                lo, hi = self.certificates["full_interaction"]
                self.assertLess(float(lo), a+d-b-c)
                self.assertLess(a+d-b-c, float(hi))
                self.assertLess(hi, -.021)
        crossed = ((4, 5, 5, 5, 4), (4, 4, 5, 4, 4))
        extra = self.meter(deposit(crossed)) - 2*(23+14)/36
        lo, hi = self.certificates["split_charge"]
        self.assertTrue(float(lo) < extra < float(hi))
        self.assertGreater(lo, 1.83)

    def test_two_charged_copies(self):
        # Independent assembly of the 100-word, two-fixture dwell from the
        # complete field solve and four unweighted permutations of labels.
        words = list(product(arm.WORDS, repeat=2))
        h = np.diag([self.meter(deposit(pair)) for pair in words])
        for i, pair in enumerate(words):
            for fixture, site in product((0, 1), (1, 3)):
                other = list(pair)
                w = list(other[fixture])
                w[site], w[site+1] = w[site+1], w[site]
                other[fixture] = tuple(w)
                h[i, i] += .5
                h[words.index(tuple(other)), i] -= .5
        energies, states = np.linalg.eigh(h)
        charged = words.index((arm.S, arm.S))
        ref = words.index((arm.R, arm.R))
        expected = 4*arm.local_meter(1)["threshold"]
        self.assertAlmostEqual(h[charged, charged]-energies[0], expected)
        records = np.array([0, 1, 3, 7, 24])
        z = np.exp(1j*np.outer(records, h[charged, charged]-energies)/3) @ states[ref]**2
        one = arm.fringe(arm.apparatus(1), "pair", records)
        np.testing.assert_allclose(z, (one/one[0])**2, atol=1e-12, rtol=0)

    def test_native_bridges_with_exterior_colours(self):
        for root, x, y, leaves, colours in arm.PENDANTS:
            for negative, gain in product((False, True), arm.GAINS):
                fixed = dict.fromkeys(leaves, arm.U)
                fixed.update(zip(colours, (1, 2, 3)*(1+negative)))
                left = arm.L if negative else arm.U
                right = arm.U if negative else arm.L
                costs = [self.full({**fixed, root: left, x: a, y: b})
                         for a, b in ((arm.L, arm.U), (arm.U, arm.L))]
                ref = np.linalg.eigvalsh(np.diag(costs)+gain*np.array([[1, -1], [-1, 1]])/2)
                charged = self.full({**fixed, root: right, x: left, y: left})
                name = "negative" if negative else "positive"
                self.assertAlmostEqual(charged-ref[0], arm.local_meter(gain)["exterior_colours_"+name])

    def test_spectral_weights_and_live_conjugation(self):
        arm.check_symmetry()
        for gain in arm.GAINS:
            device = arm.apparatus(gain)
            h, _, _, _ = device
            sector = [i for i, w in enumerate(arm.WORDS) if w[0] == arm.U]
            dual = [arm.WORDS.index(arm.conjugate(arm.WORDS[i])) for i in sector]
            np.testing.assert_array_equal(h[np.ix_(sector, sector)], h[np.ix_(dual, dual)])
            meter = arm.local_meter(gain)
            t = np.r_[0, arm.DELAYS]/3
            g = hypot(.25, gain)
            z = np.exp(1j*t*meter["threshold"])*(1-meter["high"]+meter["high"]*np.exp(-1j*t*g))
            for name in arm.SWITCHES:
                y = arm.fringe(device, name, 3*t)
                pair = name == "pair"
                self.assertAlmostEqual(np.angle(y[0]), 1/3 if pair else 1/12)
                np.testing.assert_allclose(y/y[0], z**(2 if pair else 1), atol=2e-9, rtol=0)
            arm.paired_return(device)

    def test_ordered_cadence(self):
        for gain in arm.GAINS:
            device = arm.apparatus(gain, ordered=True)
            pulse = device[-1]
            np.testing.assert_allclose(pulse.T.conj() @ pulse, np.eye(len(pulse)), atol=1e-14)
            meter = arm.ordered_meter(gain)
            records = np.r_[0, 2, arm.DELAYS]
            w, theta = meter["ground_weight"], meter["angle"]
            z = np.exp(1j*records*meter["threshold"]/3)*(w+(1-w)*np.exp(-2j*theta*records))
            for name in arm.SWITCHES:
                y = arm.fringe(device, name, records)
                np.testing.assert_allclose(y/y[0], z**(2 if name == "pair" else 1),
                                           atol=2e-9, rtol=0)
            arm.paired_return(device)

    def test_frequency_lifts(self):
        records = np.r_[0, arm.DELAYS]
        z = arm.fringe(arm.apparatus(1, ordered=True), "negative", records)
        first = arm.ordered_meter(1)["threshold"]
        for lift in (-2*np.pi, 2*np.pi, 6*np.pi):
            moved = z*np.exp(1j*lift*records/3)
            np.testing.assert_allclose(moved[2:], z[2:], atol=1e-9, rtol=0)
            lo, hi = arm.decode(moved)
            if lift == 6*np.pi:
                np.testing.assert_allclose(moved[1], z[1], atol=1e-14)
                self.assertTrue(lo <= first <= hi)
            else:
                self.assertGreater(abs(moved[1]-z[1]), 1.)
                self.assertTrue(lo <= first+lift <= hi)

    def test_cut_energy_assignment(self):
        # A local energy proportional to minus charge is a boundary term.
        # Check both strict input orders as well as every allowed dwell word.
        inputs = [(4, *x, *y) for x, y in product(((0, 6), (6, 0), (4, 5), (5, 4)), repeat=2)]
        for word in (*inputs, *arm.WORDS):
            root, a, b, d, e = (CHARGE_THIRDS[x] for x in word)
            left, right = -(a+b+3), -(d+e+3)
            self.assertEqual(left+right-root, 0)
            self.assertEqual(arm.flux(word)[::5], (left, right))
        for word, changes in ((arm.R, (0, 0)), (arm.I, (0, -3)), (arm.S, (3, -3))):
            self.assertEqual(arm.flux(word)[::5], changes)
        # The total shift is zero but the charged local operators cease
        # to transform into each other even on the self-conjugate S input.
        self.assertEqual(arm.conjugate(arm.S), arm.S)
        self.assertNotEqual(arm.flux(arm.S)[0], arm.flux(arm.S)[5])

    def test_offsets(self):
        records = np.arange(10)
        for name, sign in (("positive", 1), ("negative", -1), ("pair", 0)):
            base = arm.fringe(arm.apparatus(1.), name, records)
            for args, drift in (({"uniform_offset": .27}, 0.),
                                ({"root_offset": .07}, .07), ({"linear": .01}, -.03)):
                moved = arm.fringe(arm.apparatus(1., **args), name, records)
                expected = base/base[0] * np.exp(1j*sign*drift*records/3)
                np.testing.assert_allclose(moved/moved[0], expected, atol=1e-12, rtol=0)

    def test_readout(self):
        rng = np.random.default_rng(2026120113)
        settings = product((False, True), arm.GAINS, arm.FIXTURES, ("positive", "negative"))
        for ordered, gain, _root, name in settings:
            reading = arm.read(arm.apparatus(gain, ordered=ordered), name, rng)
            lo, hi = reading["interval"]
            target = (arm.ordered_meter if ordered else arm.local_meter)(gain)["threshold"]
            other = (arm.local_meter if ordered else arm.ordered_meter)(gain)["threshold"]
            self.assertTrue(lo <= target <= hi)
            self.assertLess(hi-lo, .000023)
            self.assertFalse(lo <= other <= hi)
            self.assertLess(abs(reading["idle_angle"]-1/12), .03)
        self.assertIsNone(arm.decode(np.zeros(len(arm.DELAYS)+1)))
        with self.assertRaises(ValueError):
            arm.decode(np.ones(len(arm.DELAYS)))


if __name__ == "__main__":
    unittest.main()
