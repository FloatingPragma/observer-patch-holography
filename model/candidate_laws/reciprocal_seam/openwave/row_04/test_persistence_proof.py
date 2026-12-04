"""Replay individual field readers using the native sharp update."""

from fractions import Fraction
import json
import unittest

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, SHARP_STOCKS, ElectricField, repair_terms
from model.candidate_laws.reciprocal_seam.openwave.row_04.persistence_proof import HERE, SAMPLES, local_floor, report
from model.candidate_laws.reciprocal_seam.openwave.row_04.test_phase_domain import camera_hexagons


class MeanReadings(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        data = json.loads((HERE / "phase-aperture.json").read_bytes())
        cls.enrolled = {(a, b): (first, second) for a, b, rank, first, second, _ in data["gateways"]
                        if rank is not None}
        cls.faces = camera_hexagons(cls.enrolled)
        cls.result = report()

    def test_native_first_eight_readings_at_every_birth(self):
        births = self.result["births"]
        self.assertEqual({tuple(row["source"]) for row in births},
                         {e for e, (first, _) in self.enrolled.items() if first >> 4 == 1})
        for row in births:
            source, receiver = tuple(row["source"]), tuple(row["receiver"])
            first, second = self.enrolled[source]
            fields = {}
            for term in repair_terms(SHARP_STOCKS[first & 3], SHARP_STOCKS[second & 3]):
                charge = CHARGE_THIRDS[term.left]
                if charge not in fields:
                    fields[charge] = ElectricField(self.enrolled, faces=self.faces)
                    fields[charge].apply_term(*source, term)
            # One sharp alternative has an identically blank differential word.
            nonzero = next(q for q in fields if fields[q].read(*source))
            field = fields[nonzero]
            sign = 1 if nonzero == 0 else -1
            readings = []
            touching = [edge for edge in self.enrolled if set(source).intersection(edge)]
            floor = Fraction(row["local_contrast"]["squared_contrast_floor"])
            for _ in range(SAMPLES):
                norm_sq = sum((field.read(*edge) / Fraction(3)) ** 2 for edge in touching)
                self.assertGreaterEqual(norm_sq, floor)
                readings.append(sign * field.read(*receiver) / Fraction(3))
                field.step()
            self.assertEqual(sum(readings) / SAMPLES, Fraction(row["mean_first_eight"]), source)
        exterior = [row for row in births if row["disjoint"]]
        self.assertEqual((len(exterior), len(births)), (29, 37))
        self.assertTrue(all(set(row["source"]).isdisjoint(row["receiver"]) for row in exterior))
        self.assertEqual(max(row["sign_at_any_start_for_all_T_at_least"] for row in exterior), 10)

    def test_isolated_pair_and_local_versus_global_minimum(self):
        pair = local_floor((3, 5), {3: {5}, 5: {3}})
        self.assertEqual((pair["squared_contrast_floor"], pair["summed_variance_floor"]), ("1", "1/4"))
        # On this path the outside sites are leaves. Keeping their divergences
        # fixed forces both outer currents to zero, giving global norm one.
        path = {0: {1}, 1: {0, 2}, 2: {1, 3}, 3: {2}}
        local = local_floor((1, 2), path)
        self.assertEqual((local["squared_contrast_floor"], local["summed_variance_floor"]), ("2/3", "1/6"))
        minimizer = {edge: Fraction(value, 3) for edge, value in [((0, 1), -1), ((1, 2), 2), ((2, 3), -1)]}
        field = ElectricField(minimizer, minimizer)
        self.assertEqual((field.enclosed([1]), field.enclosed([2])), (1, -1))
        self.assertNotEqual(field.enclosed([0]), 0)
        self.assertEqual(sum(value ** 2 for value in minimizer.values()), Fraction(2, 3))

    def test_equal_charge_control_at_a_face_free_reader(self):
        control = self.result["equal_charge_circulation_control"]
        cycle, reader = control["cycle"], control["reader"]
        current = dict.fromkeys(zip(cycle, cycle[1:] + cycle[:1], strict=True), 1)
        field = ElectricField(self.enrolled, current, faces=self.faces)
        for _ in range(5):
            self.assertTrue(all(value == 0 for value in field.divergence().values()))
            self.assertEqual(field.read(*reader), control["all_tick_contrast"])
            field.step()
        self.assertEqual(self.result["harmonic_dimension"], 66)

    def test_transverse_perturbation_and_delayed_windows(self):
        row = self.result["births"][0]
        source, receiver = tuple(row["source"]), tuple(row["receiver"])
        limit = Fraction(row["limit"])
        self.assertEqual(limit, Fraction(-1, 6))
        # This source only meets one face, which shares no seams with another
        # face. Its unit oriented circulation has zero divergence at every site.
        face = next(f for f in self.faces if source[0] in f and source[1] in f)
        rim = list(zip(face, face[1:] + face[:1], strict=True))
        self.assertTrue(all(sum(a in f and b in f for f in self.faces) == 1 for a, b in rim))
        edges = [tuple(sorted(e)) for e in rim]
        initial = {tuple(sorted((a, b))): (1 if a < b else -1) for a, b in rim}
        initial[source] += 1
        fields = [ElectricField(edges, values, faces=[face]) for values in ({source: 1}, initial)]
        words = [[], []]
        for _ in range(32):
            self.assertEqual(fields[0].divergence(), fields[1].divergence())
            for field, bank in zip(fields, words, strict=True):
                bank.append(field.read(*receiver))
                field.step()
        for start in range(20):
            # The unperturbed branch has the all-start four-read sign guarantee.
            self.assertLess(sum(words[0][start:start + 4]), 0)
        # A face perturbation preserves the limit. The telescoping error
        # uses the perturbed final B, including its sign in this chart.
        a, b = receiver
        orientation = 1 if (a, b) in rim else -1
        for field, bank in zip(fields, words, strict=True):
            error = sum(bank) / len(bank) - limit
            self.assertEqual(error, -Fraction(3 * orientation, 6 * len(bank)) * field._magnetic[face])


if __name__ == "__main__":
    unittest.main()
