from dataclasses import replace
import unittest

from model.candidate_laws.reciprocal_seam.engine import simulate
from model.candidate_laws.reciprocal_seam.openwave.row_22.source_chart import booking_bank, load_chart


class SourceSurvey(unittest.TestCase):
    def test_literal_asynchronous_journal_supplies_the_aperture_distances(self):
        chart = load_chart(12)
        indices = {p: i for i, p in enumerate(chart.owners)}
        ports = [[(chart.slots[a, b], indices[b]) for b in chart.neighbors[a]] for a in chart.owners]
        result = simulate(ports, [chart.rows[p].material[0] for p in chart.owners],
                          observer=indices[chart.donor], schedule="descending")
        journal = result["observer_journal"]
        distances = {chart.donor: 0}
        for version in journal["versions"]:
            for delivery in version["deliveries"]:
                for origin, load in delivery["readings"]:
                    row = chart.owners[origin]
                    self.assertEqual(load, chart.rows[row].material[0])
                    self.assertNotIn(row, distances)
                    distances[row] = version["version"]
        self.assertEqual(distances, chart.journal_distance)
        self.assertEqual(journal["seal_version"], chart.seal_version)

    def test_certified_versions_survive_restoring_the_exterior(self):
        outer = load_chart(24)
        for radius in (4, 8, 12, 16):
            with self.subTest(radius=radius):
                inner = load_chart(radius)
                self.assertTrue(inner.exterior_certified)
                for row in inner.exterior_certified:
                    self.assertEqual(inner.journal_distance[row], outer.journal_distance[row])
        # A missing pointer can arrive over restored exterior links.
        inner = load_chart(4)
        self.assertEqual(len(set(inner.owners).intersection(outer.journal_distance) - inner.journal_distance.keys()), 4)

    def test_initial_material_prediction_rejects_a_missing_forward_transfer(self):
        chart = load_chart(12)
        rows = chart.rows.copy()
        home = rows[chart.home]
        readings = list(home.electric)
        readings[3] = readings[chart.slots[chart.home, chart.donor]]
        rows[chart.home] = replace(home, electric=tuple(readings))
        with self.assertRaisesRegex(ValueError, "predicted forward"):
            booking_bank(replace(chart, rows=rows))
