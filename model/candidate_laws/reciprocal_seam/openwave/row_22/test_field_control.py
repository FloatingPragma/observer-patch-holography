import unittest
from dataclasses import replace
from fractions import Fraction

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_22 import field_control as work
from model.candidate_laws.reciprocal_seam.openwave.row_22 import native_work, winding_sectors
from model.candidate_laws.reciprocal_seam.openwave.row_22.source_chart import load_chart


class BookedFieldWork(unittest.TestCase):
    def test_seeded_single_colours_and_strict_weak_births(self):
        chart = load_chart(24)
        stocks = native_work.stocks_from_archive(chart)
        # Native offset-keyed draws with distinct indices behind the same positive charge.
        # The third vector requires the producer's retry after its first byte is 255.
        for owner, offset, expected in ((48006004, 1553065051, 1),
                                        (47957802, 1553016849, 3),
                                        (48005939, 1553064986, 2)):
            self.assertEqual(chart.rows[owner].offset, offset)
            self.assertEqual(chart.rows[owner].electric[5:7], (1, 1))
            self.assertEqual(stocks[owner], expected)
        # Adjacent double and vacancy became complementary lower and upper weak singles.
        self.assertEqual([stocks[p] for p in (47957863, 47957864)], [5, 4])
        self.assertEqual([chart.rows[p].material for p in (47957863, 47957864)],
                         [(2, 1, 2, 1), (0, 1, 2, 1)])
        rows = chart.rows.copy()
        born = rows[47957864]
        rows[47957864] = replace(born, electric=(*born.electric[:6], 1, born.electric[7]))
        with self.assertRaisesRegex(ValueError, "Strict birth"):
            native_work.stocks_from_archive(replace(chart, rows=rows))

    def test_a_pure_circuit_restores_distinct_spectators_and_writes_only_its_rim(self):
        chart = load_chart(4)
        reader = work.WorkReader(chart, 1, chart.primary)
        reader.stocks = {p:i % 7 for i,p in enumerate(chart.owners)}
        reader.stocks[chart.home], reader.stocks[chart.donor] = 2, 4
        initial_stocks = reader.stocks.copy()
        for face in chart.faces:
            for count in (1, -2):
                initial = {edge:reader.field.read(*edge) for edge in chart.edges}
                tags = dict(zip(chart.owners, chart.owners))
                for a, b in native_work.circulation_program(chart, face, count):
                    reader.book(a,b)
                    tags[a], tags[b] = tags[b], tags[a]
                expected = {p:count*s for p,s in (work.oriented(a,b) for a,b in work.rim(face))}
                self.assertEqual(reader.stocks, initial_stocks)
                self.assertTrue(all(original==now for original,now in tags.items()))
                self.assertTrue(all(reader.field.read(*e)-initial[e] == expected.get(e,0) for e in chart.edges))

    def test_instantaneous_route_can_retrace_an_exchange(self):
        chart = load_chart(4)
        direct, one_booking = work.replay(chart, [chart.donor, chart.home], [])
        returned, two_bookings = work.replay(chart, [chart.donor, chart.home, chart.donor], [])
        self.assertEqual((direct, one_booking), (Fraction(1, 2), 1))
        self.assertEqual((returned, two_bookings), (0, 2))

    def test_magnetic_term_is_needed_by_the_booking_ledger(self):
        chart = load_chart(4)
        reader = work.WorkReader(chart, 1, {(chart.home, chart.donor): 1})
        reader.field.step()
        initial = reader.budget()
        electric = reader.field.read(chart.donor, chart.home)
        reader.book(chart.donor, chart.home)
        self.assertEqual(reader.budget()-initial, reader.work)
        self.assertNotEqual(reader.work, -electric+Fraction(1,2))

    def test_spectral_certificate_and_periodic_exception(self):
        chart = load_chart(8)
        _, c = work.incidence(chart)
        gram = c.T@c
        for matrix in (gram, 9*np.eye(len(gram), dtype=np.int64)-gram):
            self.assertEqual(work.determinant_mod(matrix, 1009),
                             int(sp.Matrix(matrix.tolist()).det(method="domain-ge")) % 1009)
        # A Gram eigenvalue of nine leaves the integer voltage translations on a lattice.
        s = sp.Matrix([[0, sp.Rational(1,3)], [-3, 1]])
        self.assertEqual(s**2 - s + sp.eye(2), sp.zeros(2))
        self.assertEqual(s**6, sp.eye(2))

    def test_all_integer_costs_versus_independent_continuous_green_solution(self):
        chart = load_chart(4)
        records = winding_sectors.report()["terminals"]
        nodes = sorted(chart.journal_distance)
        nodes.remove(chart.donor)
        laplace = sp.Matrix([[len(chart.neighbors[a]) if a==b else -int(b in chart.neighbors[a])
                              for b in nodes] for a in nodes])
        green = laplace.inv()
        for record in records:
            owner = record["owner"]
            minimum = 0 if owner == chart.donor else green[nodes.index(owner), nodes.index(owner)]/2
            self.assertEqual(minimum, sp.Rational(record["charge_only_minimum"]))
            self.assertGreaterEqual(sp.Rational(record["attainable_infimum"]), minimum)

    def test_fixed_drive_beats_every_instantaneous_route_on_the_actual_inventory(self):
        result = native_work.report()
        for reading in result["trials"]:
            self.assertEqual(reading["wait_only"]["field_contrast_budget"], "1/2")
            self.assertLess(Fraction(reading["closed_drives"]["field_contrast_budget"]), Fraction(1,2))
            self.assertLess(Fraction(reading["closed_drives"]["net_payment"]), Fraction(1,2))
