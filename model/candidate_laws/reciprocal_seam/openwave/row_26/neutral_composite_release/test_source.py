import json
import unittest
from fractions import Fraction
from itertools import pairwise

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.neutral_composite_release import source


class SourceExperiments(unittest.TestCase):
    def test_equal_source_work_and_disjoint_control(self):
        readings = json.loads((source.HERE / "source.json").read_bytes())["panels"]
        for f in (-2, -1, 0, 1, 2):
            expectations = (
                ("rim", [f]*10, Fraction(10*f*f, 18)),
                ("hexagon", [0]*5 + [f] + [0]*4, Fraction(6*f*f, 18)),
                ("reference", [0]*10, Fraction(10*f*f, 18) + Fraction(26*f, 17*18)),
            )
            for name, mask, work in expectations:
                arm = readings[f"{name}/{f}"]
                self.assertEqual(arm["target_oriented_thirds"], mask)
                self.assertEqual(Fraction(arm["deposited_electric_work"]), work)
                low, high = arm["work_interval_billionths"]
                self.assertLessEqual(low, work * source.SCALE)
                self.assertGreaterEqual(high, work * source.SCALE)

    def test_filling_the_promised_vacancy_changes_the_write(self):
        # If both distinguished stocks have the same calibrated charge, restoring
        # the material writes zero on every bond even with unknown interior stocks.
        request, fields = source.input_chart()
        for item in source.dressed_bookings(fields).values():
            stocks = dict(request["stocks"])
            stocks.update(zip(item["support"], [1, 5, 2, 3, 5, 1, 2, 3], strict=True))
            calibrated = fields.copy()
            prefix = 0
            for a, b in source.rims.loop(list(source.PATH)):
                prefix += CHARGE_THIRDS[stocks[a]]
                calibrated[tuple(sorted((a, b)))] += prefix * (1 if a < b else -1)

            def swap(a, b):
                edge = tuple(sorted((a, b)))
                sign = 1 if a < b else -1
                term = swap_term(stocks[a], stocks[b], sign * calibrated[edge])
                self.assertEqual(term.amplitude, 1)
                calibrated[edge] = sign * term.flux
                stocks[a], stocks[b] = term.left, term.right

            # Place one of the source's other colour thirds at the nominal vacancy
            # by an enrolled endpoint transposition. It keeps Gauss on every owner.
            donor = next(a for a, code in request["stocks"] if code == 1 and a != item["writer"])
            contacts = list(pairwise(source.access_path(fields, donor, item["vacancy"])))
            for a, b in contacts + contacts[-2::-1]:
                swap(a, b)
            self.assertEqual(stocks[item["vacancy"]], 1)
            initial_stocks = stocks.copy()
            initial_fields = calibrated.copy()
            for a, b in item["swaps"]:
                swap(a, b)
            self.assertEqual(stocks, initial_stocks)
            self.assertEqual(calibrated, initial_fields)
