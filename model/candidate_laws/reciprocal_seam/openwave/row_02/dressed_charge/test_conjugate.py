"""Verify the contact, interaction and detector records without the static solver."""

from fractions import Fraction as F
from itertools import product
import json
import unittest

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import conjugate as c


def quadratic(field):
    electric = sum(field.read(*edge)**2 for edge in field._flux)
    mixed = sum(b * sum(field.read(*edge) for edge in field._faces[face])
                for face, b in field._magnetic.items())
    return (electric + sum(b*b for b in field._magnetic.values()) - mixed/3)/36


class ConjugateTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(c.RECEIPT.read_bytes())
        cls.edges = list(map(tuple, cls.data["edges"]))
        cls.faces = json.loads(c.WIRING.read_bytes())["faces"]

    def field(self, values):
        return ElectricField(self.edges, dict(zip(self.edges, map(F, values), strict=True)),
                             faces=self.faces)

    def test_absolute_conjugation(self):
        psi = dict(self.data["potential"])
        star = [psi[i]-psi[j] for i, j in self.edges]
        self.assertEqual(sum(f*f for f in star), 52)
        self.assertEqual(self.field(star).divergence(), {
            i: -3 if i in c.ACTIVE else 2 if i in c.COLOURS else 0 for i in psi})
        # Add a circulation to the archived-aperture preparation. Its magnetic
        # response checks the mixed term, beyond stationary electrostatics.
        original = self.field(self.data["pair"]["electric_thirds"])
        for i, j in zip(self.faces[1], self.faces[1][1:]+self.faces[1][:1], strict=True):
            original._put(i, j, original.read(i, j) + F(2, 5))
        reflected = self.field([f-original.read(*edge) for f, edge in zip(star, self.edges, strict=True)])
        expected = quadratic(original)
        for _ in range(4):
            self.assertEqual(quadratic(original), expected)
            self.assertEqual(quadratic(reflected), expected)
            for f, edge in zip(star, self.edges, strict=True):
                self.assertEqual(original.read(*edge)+reflected.read(*edge), f)
            original.step()
            reflected.step()

    def test_interaction(self):
        # Independently complement the upper/lower bits of each weak stock.
        weak = (0, 4, 5, 6)
        opposite = dict(zip(weak, reversed(weak), strict=True))
        for x, y in product(weak, repeat=2):
            i, j = opposite[x], opposite[y]
            f = F(19, 7)
            # Hopping on each active contact has star=0. All branches,
            # including the signed strict collar, must agree at the output.
            for terms in (repair_terms, lambda a, b, z: (swap_term(a, b, z),)):
                expected = {(t.left, t.right, t.flux, t.collar): t.amplitude
                            for t in terms(i, j, -f)}
                paired = {}
                for t in terms(x, y, f):
                    collar = (t.collar[0], -t.collar[1]) if t.collar else None
                    paired[opposite[t.left], opposite[t.right], -t.flux, collar] = (
                        -t.amplitude if collar else t.amplitude)
                self.assertEqual(expected, paired)
        self.assertEqual(self.data["weak_sector_size"], 36)
        self.assertNotEqual(len(set(self.data["enlarged_chart_active_potentials"])), 1)

    def test_work_assignment(self):
        data = self.data
        for name in ("reference", "pair", "reflected_reference", "reflected_pair", "near", "singles"):
            record = data[name]
            electric = self.field(record["electric_thirds"])
            labels = dict(data["colours"]) | dict(zip(c.ACTIVE, record["stocks"], strict=True))
            for site, charge in electric.divergence().items():
                self.assertEqual(charge, CHARGE_THIRDS[labels.get(site, 0)])
            for face in self.faces:
                self.assertEqual(sum(electric.read(i, j) for i, j in
                                     zip(face, face[1:]+face[:1], strict=True)), 0)
            self.assertEqual(quadratic(electric) + sum(map(F, record["material_means"])),
                             F(record["total"]))
        def difference(first, second, centered):
            a, b = [data[k]["raw_and_centered_halves"][centered] for k in (first, second)]
            return [F(x)-F(y) for x, y in zip(a, b, strict=True)]
        raw = difference("pair", "reference", 0)
        balanced = difference("pair", "reference", 1)
        self.assertEqual(raw, [F(47, 68), -F(9, 68)])
        self.assertEqual(raw[::-1], difference("reflected_pair", "reflected_reference", 0))
        self.assertEqual(balanced, [F(19, 68)]*2)
        self.assertEqual(F(data["pair"]["total"])-F(data["reference"]["total"]), F(563, 34))
        self.assertEqual(F(data["near"]["total"])-F(data["reference"]["total"]), 32+F(1, 816))
        self.assertEqual(data["pair"]["electric_thirds"], data["singles"]["electric_thirds"])
        self.assertEqual(F(data["singles"]["total"])-F(data["reference"]["total"]), -F(15, 34))
        self.assertEqual(sum(map(F, data["pair"]["half_contrast_means"])), 9)

    def test_causal_route(self):
        for index, result in enumerate([*self.data["repair"], self.data["withheld"]]):
            field = self.field(self.data["pair"]["electric_thirds"])
            labels = c.stocks(c.PAIR)
            initial = quadratic(field)
            for row in result["history"]:
                a, b = row["owners"]
                word = (labels.get(a, 0), labels.get(b, 0), field.read(a, b))
                before = quadratic(field)
                if row["record"] != 6 or index < 4:
                    term = (repair_terms(*word)[index] if row["record"] == 6 else swap_term(*word))
                    field.apply_term(a, b, term)
                    labels[a], labels[b] = term.left, term.right
                self.assertEqual(field.read(a, b), -field.read(b, a))
                self.assertEqual(field.read(a, b)-word[2], row["current"])
                field.step()
                self.assertEqual(quadratic(field)-before, F(row["work"]))
            self.assertEqual(quadratic(field)-initial, F(result["field_work"]))
            self.assertEqual([labels[x] for x in c.ACTIVE], result["outcome"])
            self.assertEqual(result["matched"], index in (0, 2))
            for value in result["receiver"]["outward_thirds"]:
                self.assertEqual(field.read(*c.PROBE), F(value))
                field.step()
        high, low = self.data["repair"][:2]
        self.assertGreater(F(high["receiver"]["resolution_interval"][0]),
                           F(low["receiver"]["resolution_interval"][1]))
        self.assertEqual(low["receiver"], self.data["withheld"]["receiver"])

    def test_replay(self):
        self.assertEqual(self.data, c.report())
