"""Controls for the enclosure registrations and complete archived meter outcomes."""
import copy
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe import source
from model.candidate_laws.reciprocal_seam.openwave.row_26.compact_probe.source_wiring import centroid, neighbor


class EnclosureSource(unittest.TestCase):
    def test_registered_counts_and_native_input(self):
        readings = source.audit(source.deposit())
        self.assertTrue(source.matches(source.HERE/"source.json", readings))
        self.assertEqual(readings["copies"], 62128128)
        self.assertEqual(sum(readings["native_appointments"].values()), 342)

    def test_reassigning_the_outside_prep_and_reversing_a_cut_fail(self):
        for field in ("outer_dark", "cut_edges"):
            with self.subTest(field=field):
                data = copy.deepcopy(source.deposit())
                registered = data["enclosure"]["fixtures"][0]
                if field == "outer_dark":
                    registered[field] = registered["center"]
                else:
                    u, p, v, q = registered[field][0]
                    registered[field][0] = [v,q,u,p]
                with self.assertRaisesRegex(ValueError, "source or a reader"):
                    source.geometry(data)

    def test_sampler_and_physical_falsifiers(self):
        f = source.fixtures()[0]
        h, groups = source.graph_instruments(f)
        compact, _, bright, _ = source.deposit()["enclosure"]["runs"][:4]
        recorded = copy.deepcopy(compact)
        recorded["journal"][0]["shell_port_clicks"][0] = 1
        with self.assertRaisesRegex(ValueError, "compact source reached"):
            source.audit_run(f, h, groups, "compact-inside", recorded)

        swapped = copy.deepcopy(bright)
        counts = swapped["journal"][0]["cut_plus_minus"][0]
        counts.reverse()
        with self.assertRaisesRegex(ValueError, "rejects the detector law"):
            source.audit_run(f, h, groups, "bright-outward", swapped)

        # A one-click change is below the statistical allowance but fails an exact seeded replay.
        close = copy.deepcopy(bright)
        close["journal"][0]["region_clicks"] += 1
        source.audit_run(f, h, groups, "bright-outward", close)
        with self.assertRaisesRegex(ValueError, "Seeded binary reading differs"):
            source.audit_run(f, h, groups, "bright-outward", close, replay=True)

    def test_triangular_chart_and_unavailable_directions(self):
        points = [centroid(1,i) for i in range(4)]
        center = points[3]
        directions = 0 | 1<<2 | 2<<4
        self.assertEqual({neighbor(center,directions,s) for s in range(3)}, set(points[:3]))
        for s in range(3):
            self.assertEqual(neighbor(neighbor(center,directions,s),directions,s), center)
        self.assertIsNone(neighbor(center,3,0))
