import json
import unittest
from pathlib import Path

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.energy_flow import measure


HERE = Path(__file__).parent
Q = sp.Rational


def guide_energy():
    """Rebuild the five exchange matrices from target material and electric words."""
    data = json.loads((HERE.parent / "free_scale/words.json").read_text())
    words = [(tuple(w["stocks"]), tuple(map(Q, w["field"]))) for w in data["balanced"]["words"]]
    sites, path = data["sites"], data["path"]
    edges = [tuple(edge) for edge in data["edges"]]
    total, moment = sp.zeros(6), sp.zeros(6)
    for pitch, (left, right) in enumerate(zip(path, path[1:])):
        a, b = sites.index(left), sites.index(right)
        edge = tuple(sorted((left, right)))
        orientation = 1 if edge == (left, right) else -1
        swap = sp.zeros(6)
        for column, (labels, fields) in enumerate(words):
            before, after = labels[a], labels[b]
            stocks, flux = list(labels), list(fields)
            stocks[a], stocks[b] = after, before
            flux[edges.index(edge)] += 3 * orientation * (int(before == 5) - int(after == 5))
            row = words.index((tuple(stocks), tuple(flux)))
            swap[row, column] = 1
        term = (sp.eye(6) - swap) / 2
        total += term
        moment += (pitch + Q(1, 2)) * term
    return total, moment


def expect(state, operator):
    return sp.expand((state.H * operator * state)[0] / (state.H * state)[0])


def derivative(generator, observable):
    return sp.I * (generator * observable - observable * generator)


class EnergyFlow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.energy, cls.moment = guide_energy()
        cls.position = sp.diag(*range(6))
        cls.rows = [measure.read(measure.acquire(t, 6), sp.S.One) for t in measure.SETTINGS]

    def test_currents_from_joint_word_continuity_equations(self):
        # Independent Heisenberg derivatives include the unequal midpoint weights,
        # the boundary terms and the untouched field sectors of every target word.
        for t in (*measure.SETTINGS, -Q(1, 3), sp.S.Zero):
            c, s = (1-t**2)/(1+t**2), 2*t/(1+t**2)
            state = sp.Matrix([sp.expand((c + sp.I*s)**k) for k in range(6)])
            for gain in (sp.S.One, Q(1, 2)):
                energy, moment = gain * self.energy, gain * self.moment
                direct = (expect(state, energy), expect(state, derivative(energy, self.position)),
                          expect(state, derivative(energy, moment)))
                read = measure.read(measure.acquire(t, 6), gain)
                self.assertEqual(read, direct)
                self.assertEqual(read, (5*gain*(1-c)/6, 5*gain*s/6, 4*gain**2*(1-c)*s/6))

    def test_centroid_and_full_midpoint_load(self):
        # Two of the six rim bonds have load contrast at each charged word.
        # For an endpoint one of them is the closing (still load-active) bond.
        data = measure.run()
        rim = list(zip(range(6), [1, 2, 3, 4, 5, 0]))
        moment = [sum(8*Q(a+b, 2) for a, b in rim if k in (a, b)) for k in range(6)]
        self.assertEqual(moment, [24, 16, 32, 48, 64, 56])
        self.assertEqual(data["midpoint_load_moments"], moment)
        self.assertEqual(data["midpoint_flow_shift_per_velocity"], -Q(48, 5))
        rest = sp.Integer(20)  # 16 actual load units plus an illustrative scalar 4.
        for t, (work, velocity, flow) in zip(measure.SETTINGS, self.rows):
            c, s = (1-t**2)/(1+t**2), 2*t/(1+t**2)
            state = sp.Matrix([sp.expand((c+sp.I*s)**k) for k in range(6)])
            total = self.energy + rest*sp.eye(6)
            midpoint = self.moment + sp.diag(*moment) + (rest-16)*self.position
            charge_centered = self.moment + rest*self.position
            actual = expect(state, derivative(total, midpoint))
            self.assertEqual(actual, (rest - Q(48, 5))*velocity + flow)
            energy_speed = expect(state, derivative(total, charge_centered)) / expect(state, total)
            self.assertEqual(energy_speed - velocity, -work*velocity / (25*(rest+work)))
            self.assertLess(energy_speed, velocity)

    def test_four_settings_with_unknown_rest_and_energy_transport(self):
        # The third divided difference of a cubic is its leading coefficient.
        # Allow three independent unknowns (rest, transported offset, common speed).
        M, B, c2 = sp.symbols("M B c2")
        works = [w for w, _, _ in self.rows]
        self.assertEqual(len(set(works)), 4)
        divided = 0
        for w, v, flow in self.rows:
            residual = (B*v + flow)**2 / w - c2*(2*M + w)
            divided += residual / sp.prod(w - x for x in works if x != w)
        self.assertEqual(sp.expand(divided), -Q(24, 25)**2)

    def test_recover_known_relativistic_rest_and_signal_speed(self):
        # Four individual on-shell momenta. t = tanh(rapidity/2) makes energy,
        # speed, momentum and the energy-current records rational.
        rest, c = sp.Integer(2), Q(3, 2)
        rows = []
        for t in (Q(1, 5), Q(1, 4), Q(1, 3), Q(1, 2)):
            energy = rest*(1+t*t)/(1-t*t)
            momentum = (rest/c)*2*t/(1-t*t)
            velocity = c**2*momentum/energy
            self.assertEqual(energy**2 - (c*momentum)**2, rest**2)
            work = energy - rest
            rows.append((work, velocity, c**2*momentum - rest*velocity))
        fit = measure.shell_comparison(rows)
        self.assertEqual(fit["first_two_positive_fits"],
                         [{"rest_interval": ["2", "2"], "speed_squared_at_midpoint": [2.25]*4}])
        self.assertEqual(fit["common_polynomial_degree_after_each_held_read"], [1, 1])
        altered = list(rows)
        w, v, f = altered[-1]
        altered[-1] = (w, v, f + Q(1, 1000))
        self.assertEqual(measure.shell_comparison(altered)["common_polynomial_degree_after_each_held_read"],
                         [1, 0])
        # A half-rest, half-moving preparation has the same microscopic mass
        # on BOTH constituents of the mixture. The expectation four-vector is
        # generally off their common sharp-momentum shell. This is the scope
        # of the comparison even with perfectly relativistic underlying data.
        mixed = list(rows)
        mixed[-1] = tuple(x/2 for x in rows[-1])
        mean_energy = rest + mixed[-1][0]
        mean_momentum = (rest*mixed[-1][1] + mixed[-1][2])/c**2
        self.assertGreater(mean_energy**2 - (c*mean_momentum)**2, rest**2)
        self.assertEqual(measure.shell_comparison(mixed)["common_polynomial_degree_after_each_held_read"],
                         [1, 0])


if __name__ == "__main__":
    unittest.main()
