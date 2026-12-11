import itertools
import hashlib
import json
import math
import unittest
from collections import Counter
from fractions import Fraction
from pathlib import Path

import sympy as sp


HERE = Path(__file__).parent


class ServiceFlight(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.receipt = json.loads((HERE / "flight.json").read_text())

    def test_terminal_for_every_order(self):
        # After its first move the occupied word can never reverse. A crossed
        # bond has spent its only service. Use order ranks, not swap updates.
        home = self.receipt["path"].index(self.receipt["launch"])
        ends = []
        for order in itertools.permutations(range(5)):
            rank = {bond: pos for pos, bond in enumerate(order)}
            direction = 1 if rank[home] < rank[home - 1] else -1
            bond = home if direction == 1 else home - 1
            last = -1
            end = home
            while bond in rank and rank[bond] > last:
                end += direction
                last, bond = rank[bond], bond + direction
            ends.append(end)
        self.assertEqual(self.receipt["hits_lexicographic_edge_order"], ends)
        self.assertEqual(self.receipt["orders"], len(ends))

    def test_closed_form_tails(self):
        # k successive bonds must occur in increasing order and the bond on
        # the opposite side of home can occupy any slot after the first.
        counts = self.receipt["endpoint_totals"]
        total = sum(counts)
        self.assertEqual(total, math.factorial(5))
        self.assertEqual(counts[2], 0)
        for k in (1, 2):
            self.assertEqual(Fraction(sum(counts[:3-k]), total),
                             Fraction(k, math.factorial(k + 1)))
        for k in (1, 2, 3):
            self.assertEqual(Fraction(sum(counts[2+k:]), total),
                             Fraction(k, math.factorial(k + 1)))

    def test_independent_hand_and_one_load_electric_cut(self):
        for key, hit in (("left_to_right", 1), ("right_to_left", 3), ("transport_held", 2),
                         ("clock_held", 1)):
            panel = self.receipt[key]
            expected_hand = [1] * 6 if key == "clock_held" else [1, 0, 1, 0, 1, 0]
            self.assertEqual(panel["clock"], expected_hand)
            self.assertEqual(panel["hit"], hit)
            self.assertEqual(panel["terminal_by_receiver"],
                             [[1, -3] if j == hit else [0, 0] for j in range(6)])
        self.assertTrue(set(self.receipt["clock_owners"]).isdisjoint(self.receipt["path"]))

    def test_force_reversal_on_the_measured_words(self):
        hits = self.receipt["hits_lexicographic_edge_order"]
        encoded = json.dumps(hits, separators=(",", ":")).encode("ascii")
        for panel in self.receipt["winding_comparisons"]:
            slope = Fraction(panel["orientation"], 2)
            for cal in panel["calibration"]:
                before, after = map(Fraction, cal["flux_before_after"])
                self.assertEqual(after - before, 3)
                self.assertEqual(Fraction(cal["work"]), (after**2 - before**2) / 36)
                self.assertEqual(Fraction(cal["work"]), cal["orientation"] * slope)
            common = hashlib.sha256(encoded).hexdigest()
            self.assertEqual(panel["hit_sequence_sha256"], common)
            self.assertEqual(panel["orders_compared"], math.factorial(5))
            self.assertEqual(panel["work_totals"], Counter(str((j - 2) * slope) for j in hits))
            self.assertEqual(panel["ascending_descending"],
                             [{"hit": h, "electric_work": str((h - 2) * slope)}
                              for h in (hits[0], hits[-1])])

    def test_odd_gain_and_subdivision(self):
        # On an odd dressed exchange mode the relative phase is exp(-i*pi*g*t).
        # Reduce it in half-turns. Equal odd-mode phases imply equality of the
        # full contact, including observations in a coherent basis.
        def phase(gain, time):
            return (gain * time) % 2

        for time in range(17):
            for gain in (1, 3, 5, 33):
                self.assertEqual(phase(gain, time), phase(1, time))
        for denom in (2, 3, 4, 12):
            for j in range(denom + 1):
                self.assertEqual(phase(1, Fraction(j, denom)),
                                 phase(1 + 2 * denom, Fraction(j, denom)))
        third = Fraction(1, 3)
        for gain, transfer in ((1, Fraction(1, 4)), (3, Fraction(1)), (7, Fraction(1, 4))):
            # cos(pi*x) for the phase residues used here, exactly.
            cosine = {third: Fraction(1, 2), 1: -1}[phase(gain, third)]
            self.assertEqual((1 - cosine) / 2, transfer)

    def test_interleaved_field_and_exact_circuit_witness(self):
        source = json.loads((HERE.parent / "free_scale/words.json").read_bytes())
        chart = json.loads((HERE.parents[2] / "row_30/collective-wiring.json").read_bytes())
        faces = chart["faces"]
        edges = [tuple(edge) for edge in source["edges"]]
        incidence = sp.zeros(len(faces), len(edges))
        for i, face in enumerate(faces):
            for a, b in itertools.pairwise([*face, face[0]]):
                incidence[i, edges.index(tuple(sorted((a, b))))] = 1 if a < b else -1
        gram = incidence * incidence.T
        self.assertEqual(gram, sp.Matrix([[6, -1, 0], [-1, 6, -1], [0, -1, 6]]))
        root = sp.sqrt(2)
        mode = sp.Matrix([1, root, 1])
        self.assertEqual(gram * mode, ((6 - root) * mode).applyfunc(sp.expand))
        self.assertEqual(math.gcd(9, 6**2 - 2), 1)

        rim = [*faces[1], faces[1][0]]
        weights = []
        for a, b in itertools.pairwise(rim):
            column = incidence[:, edges.index(tuple(sorted((a, b))))]
            weights.append(mode.dot(column) * (1 if a < b else -1))
        self.assertEqual(Counter(weights), {root: 4, root - 1: 2})
        for count in range(1, 7):
            for earliest in itertools.combinations(weights, count):
                coefficient = sp.expand(sum(earliest))
                self.assertEqual(coefficient.coeff(root), count)
                self.assertNotEqual(count % 9, 0)

        # Direct evolution of three circulations and three face readings.
        # C C^T couples the turns, independently of the edge-wise Collider update.
        initial = sp.Matrix(list(map(sp.Rational, source["balanced"]["words"][2]["field"])))
        panels = self.receipt["circuit_field_readings"]
        self.assertEqual(len(panels), 6)
        for panel in panels:
            route = rim + list(reversed(faces[1])) if panel["retrace"] else rim
            ticks = panel["ticks_after_each_exchange"]
            self.assertEqual(panel["clock"], [int(i % 2 == 0) for i in range(len(route))])
            self.assertEqual(panel["home_load_and_charge"], [1, -3])
            for moving, key in [(True, "moving_circulations"), (False, "held_circulations")]:
                circulation, magnetic = incidence * initial, sp.zeros(3, 1)
                for (a, b), steps in zip(itertools.pairwise(route), ticks, strict=True):
                    if moving:
                        column = incidence[:, edges.index(tuple(sorted((a, b))))]
                        circulation += (3 if a < b else -3) * column
                    for _ in range(steps):
                        magnetic -= circulation / 3
                        circulation += gram * magnetic / 3
                self.assertEqual(list(map(str, circulation)), panel[key])
            self.assertEqual(panel["moving_circulations"] == panel["held_circulations"],
                             panel["retrace"])
            if not panel["retrace"]:
                denominator = 9 ** sum(ticks)
                differences = [(Fraction(a) - Fraction(b)) / 3 for a, b in zip(
                    panel["moving_circulations"], panel["held_circulations"], strict=True)]
                self.assertTrue(all(denominator % d.denominator == 0 for d in differences))
                self.assertGreaterEqual(denominator * max(map(abs, differences)), 1)


if __name__ == "__main__":
    unittest.main()
