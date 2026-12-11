"""Independent seam and face calculations for the three-tip interference record."""

from fractions import Fraction
import unittest

import numpy as np
from scipy.special import ndtr

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import six_charge_field as six


def direct(c, left, right):
    """Time-ordered electric kicks in raw seam and face coordinates."""
    h, kappa = 1/3, 18
    eye, unit = np.eye(len(c)), np.eye(c.shape[1])
    bracket = np.block([[np.zeros_like(eye), c], [-c.T, np.zeros_like(unit)]])
    metric = np.block([[eye, -h*c/2], [-h*c.T/2, unit]])
    step = np.block([[eye-h*h*c@c.T, h*c], [-h*c.T, unit]])
    values, modes = np.linalg.eigh(metric)
    root = (modes*np.sqrt(values))@modes.T
    freq, axes = np.linalg.eigh(1j*root@bracket@root)
    basis = np.linalg.solve(root, axes)
    cov = kappa/2*((basis*abs(freq))@basis.conj().T).real
    ordered = []
    for arm, path in enumerate((left, right)):
        transfer = np.eye(len(eye), len(metric))
        kicks = []
        for field in path.fields:
            kicks.append(h/kappa*field@transfer)
            transfer = transfer@step
        ordered.extend(kicks if arm == 0 else [-v for v in kicks[::-1]])
    shifts = np.array(ordered)
    net = shifts.sum(axis=0)
    phase = h/(2*kappa)*(np.sum(left.fields**2)-np.sum(right.fields**2))
    phase -= kappa/2*np.triu(shifts@bracket@shifts.T, 1).sum()
    return np.exp(1j*phase - net@cov@net/2), cov


class SixField(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ap = six.Aperture()

    def test_splitting(self):
        words = list(self.ap.stationary(True, False))
        self.assertEqual([x["circulation"] for x in words], [[6, 0, 0], [3, 0, 0], [0, 0, 0]])
        self.assertEqual([x["nonradiating"] for x in words], ["7/17", "147/272", "7/12"])
        for x in words:
            self.assertEqual(Fraction(x["face"])+Fraction(x["nonradiating"]), Fraction(7, 12))
            self.assertGreater(Fraction(x["harmonic"]), 0)

    def test_sharp_receiver(self):
        w = self.ap.w
        chart = six.clock.checked(six.clock.HERE.parents[1] / "row_30/collective-wiring.json",
                                  w["wiring_sha256"])
        edges = list(map(tuple, w["edges"]))
        x, y = (six.tree.PREFIX+i for i in six.REMOTE)
        k = edges.index((x, y))
        left, right = self.ap.histories()
        self.assertEqual(len(left.fields), 13)
        raw, cov = direct(self.ap.c, left, right)
        np.testing.assert_allclose(raw, self.ap.overlap(left, right), atol=1e-12, rtol=0)
        for i, arm in enumerate((left, right)):
            self.assertEqual(sum(sum(row*row) for row in arm.fields), 297)
            # By linearity each impulse can undergo its remaining steps separately.
            value = Fraction(0)
            previous = np.zeros(len(edges), int)
            for n, field in enumerate(arm.fields):
                initial = dict(zip(edges, map(int, field-previous), strict=True))
                state = ElectricField(edges, initial, faces=chart["faces"])
                previous = field
                for _ in range(len(arm.fields)-n):
                    state.step()
                self.assertEqual(state.read(x, y), -state.read(y, x))
                value += state.read(x, y)
            value = float(value)
            self.assertAlmostEqual(value, self.ap.witness(arm)["mean"])
            self.assertAlmostEqual(ndtr(value/np.sqrt(cov[k, k])), [.44450628, .52057198][i])
            self.assertAlmostEqual(self.ap.witness(arm)["positive"], [.44450628, .52057198][i])

    def test_arms(self):
        a, b = six.gate(0), six.gate(1)
        probes = [(six.gate(0, False), a), (a+b, b+a), ((a+b)*3, (b+a)*3)]
        for label in ("compact", "vacuum", "gradient"):
            for j, pair in enumerate(probes):
                left, right = [list(self.ap.histories(probe=p, selection=label)) for p in pair]
                value = self.ap.flag(left, right)
                raw = 0j
                for x in left:
                    for y in right:
                        if x.end == y.end:
                            amp, _ = direct(self.ap.c, x, y)
                            np.testing.assert_allclose(amp, self.ap.overlap(x, y), atol=5e-12, rtol=0)
                            raw += amp*x.sign*y.sign/2
                self.assertAlmostEqual(value["minus"], (1-raw.real)/2)
                self.assertAlmostEqual(value["quarter_turn_minus"], (1+raw.imag)/2)
                self.assertAlmostEqual(value["visibility"], abs(raw))
                self.assertAlmostEqual(self.ap.flag(left, left)["minus"], 0.)
                if label == "compact":
                    self.assertAlmostEqual(value["minus"], [.89031195, .64420941, .23081795][j])

    def test_three_mode_alternative(self):
        a, b = six.gate(0), six.gate(1)
        for far in (False, True):
            left, right = [self.ap.histories(far=far, probe=p*3) for p in (a+b, b+a)]
            for i, (x, y) in enumerate(zip(left, right, strict=True)):
                self.assertEqual(x.end, i)
                self.assertEqual(y.end, i)
                self.assertEqual(len(x.fields), 79)
                # The tree phase and every local word count agree exactly.
                self.assertEqual(sorted(map(tuple, x.fields)), sorted(map(tuple, y.fields)))
                cost = six.difference_cost(self.ap.c, x, y)
                self.assertIsInstance(cost, Fraction)
                self.assertGreater(cost, Fraction([297, 208][i], 100))
                self.assertLess(abs(self.ap.overlap(x, y)), np.exp(-float(cost)/6))
            self.assertGreater(self.ap.panel(far=far)["reverse_cycles"]["minus_lower"], .17)
        neutral = self.ap.panel(charged=False)
        self.assertAlmostEqual(neutral["reverse_cycles"]["minus"], .09759970)

    def test_remote_history(self):
        memory = self.ap.memory()
        self.assertEqual(memory["remote_determinant"], "-1/14348907")
        self.assertEqual(memory["kick_limit"], 8)
        self.assertEqual(memory["coefficients"], [81, -216, 304, -216, 81])
        a, b = six.gate(0), six.gate(1)
        forward, reverse = [self.ap.histories(probe=p*3) for p in (a+b, b+a)]
        for x, y in zip(forward, reverse, strict=True):
            impulses = np.diff(x.fields-y.fields, axis=0, prepend=0) @ self.ap.c
            self.assertTrue(np.all(impulses[:, 1:] == 0))
            self.assertLessEqual(np.max(abs(impulses)), 8)
            self.assertGreater(np.max(abs(impulses)), 0)
        probabilities = np.array(self.ap.panel()["reverse_cycles"]["remote_positive"])
        np.testing.assert_allclose(probabilities[:, :, 0],
                                   [[.22825704, .39448967], [.62639113, .80536573]], atol=1e-8)
        self.assertGreater(np.min(abs(probabilities[0, :, 3]-probabilities[1, :, 3])), .51)

    def test_weak_generator(self):
        up = np.array([[0, 1], [0, 0]])
        eye = np.eye(2, dtype=int)
        total = sum(np.kron(np.kron(x, y), z) for x, y, z in
                    [(up, eye, eye), (eye, up, eye), (eye, eye, up)])
        # U=0, L=1. Index columns by lone upper, rows by lone lower.
        matrix = total[np.ix_([4, 2, 1], [3, 5, 6])]
        np.testing.assert_array_equal(matrix, 1-np.eye(3))
        effect = matrix.T @ matrix
        np.testing.assert_array_equal(effect @ effect, 5*effect-4*np.eye(3))
        for state, value in (([1, -1, 0], 1), ([1, 1, -2], 1), ([1, 1, 1], 4)):
            np.testing.assert_array_equal(effect @ state, value*np.array(state))
        for far in (False, True):
            ordinary = list(self.ap.histories(far=far))
            loaded = list(self.ap.histories(far=far, reservoir=True))
            for x, y in zip(ordinary, loaded, strict=True):
                np.testing.assert_array_equal(x.fields, y.fields)
            for source in loaded:
                up_paths = list(self.ap.transfer([source], 4, far))
                self.assertEqual(sorted(x.end for x in up_paths), list(np.flatnonzero(matrix[:, source.end])))
                for x in up_paths:
                    self.assertEqual(x.fields[-1] @ x.fields[-1], 24+3*far)
                    down_paths = list(self.ap.transfer([x], 5, far))
                    self.assertEqual(sorted(y.end for y in down_paths), list(np.flatnonzero(matrix[x.end])))
                    for y in down_paths:
                        self.assertEqual(y.fields[-1] @ y.fields[-1], 21+3*far)

    def test_weak_return(self):
        # Reconstruct the two current impulses from the terminal words.
        # Use the raw ordered-commutator check even when a path returns all labels.
        def append(path, target, idle, sign):
            t = six.tree.TIPS[3-path.end-target]
            i = self.ap.edges.index(tuple(sorted((six.tree.HUB, t))))
            f = path.fields[-1].copy()
            f[i] += sign*(3 if t < six.tree.HUB else -3)
            steps = [path.fields, *([path.fields[-1]]*idle), f]
            return six.History(path.sign, target, np.vstack(steps))

        def raw(paths):
            return sum(x.sign*y.sign*direct(self.ap.c, x, y)[0].real
                       for x in paths for y in paths if x.end == y.end)/2

        reading = self.ap.weak_probe()
        raised = [append(x, i, 0, 1) for x in self.ap.histories() for i in range(3) if i != x.end]
        self.assertAlmostEqual(reading["uniform_and_lower"], raw(raised)/9)
        self.assertAlmostEqual(reading["uniform_and_lower"], .13407019)
        self.assertAlmostEqual(reading["aligned_doublet_weight"], .93112276)
        returns = reading["joint_return_by_extra_wait"]
        for n in (0, 3):
            paths = [append(x, i, n, -1) for x in raised for i in range(3) if i != x.end]
            self.assertAlmostEqual(returns[n], raw(paths)/81)
        self.assertAlmostEqual(returns[0], .02493017)
        self.assertAlmostEqual(returns[3], .02351277)
        self.assertGreater(reading["static_return"]-returns[3], .00158)

    def test_colour_prelude(self):
        prelude, start = self.ap.colour_start()
        self.assertEqual(prelude.shape, (7, 36))
        target = prelude[-1]
        delta = np.array(list(map(Fraction, start["electric_offset"])))
        b = np.array(list(map(Fraction, start["magnetic"])))
        # In a frame tracking the transport, only the faces drive the offsets.
        c = self.ap.c.astype(int)
        for word in prelude:
            b -= (c.T @ (word+delta))*Fraction(1, 3)
            delta += (c @ b)*Fraction(1, 3)
        np.testing.assert_array_equal(delta, 0)
        np.testing.assert_array_equal(b, 0)
        np.testing.assert_array_equal(target, self.ap.compact(six.tree.source(True, False, (1, 2, 3))))
        uncorrected = self.ap.weak_probe(prelude=prelude)
        self.assertAlmostEqual(uncorrected["uniform_and_lower"], .13638314)


if __name__ == "__main__":
    unittest.main()
