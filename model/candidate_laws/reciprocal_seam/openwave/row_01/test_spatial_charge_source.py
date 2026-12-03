"""Source, booking, collar and aperture controls for the spatial charge reader."""

from collections import Counter
from fractions import Fraction
import json
import unittest

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField
from model.candidate_laws.reciprocal_seam.openwave.row_01.spatial_charge_source import (
    APERTURE, CATALOGUE, CATALOGUE_RECEIVER, PRIMARY, balanced_preparation, capture,
    catalogue_camera, source_camera, source_runs, terminal_controls,
)


class SpatialChargeSourceTest(unittest.TestCase):
    def test_primary_rank16_birth_and_prescribed_exchange(self):
        source, partner, receiver = 1557806313, 1557806318, 1557806315
        birth = source, partner
        camera = source_camera()
        archive = json.loads((APERTURE / "phase-aperture.json").read_bytes())
        raw = {(p, q): (rank, a, b, delta) for p, q, rank, a, b, delta in archive["gateways"]}
        self.assertEqual(raw[birth], (16, 24, 18, 0))
        self.assertEqual(raw[source, receiver], (25, 1, 4, 0))
        route = source, receiver
        _, _, before = balanced_preparation(camera, birth, route)
        run = source_runs(camera, birth, route)
        observed = Counter()
        for limb in run.limbs:
            pre, post = limb.parked[0], limb.transported[0]
            weight = limb.amplitude**2
            birth_change = pre.read(*birth) - before[birth]
            crossing_change = post.read(source, receiver) - pre.read(source, receiver)
            self.assertEqual(post.stocks[source], pre.stocks[receiver])
            self.assertEqual(post.stocks[receiver], pre.stocks[source])
            self.assertEqual(post.stocks[partner], pre.stocks[partner])
            self.assertEqual(post.read(receiver, source) - pre.read(receiver, source), -crossing_change)
            self.assertEqual(crossing_change, -CHARGE_THIRDS[post.stocks[receiver]])
            observed[birth_change, crossing_change, limb.collar] += weight
            self.assertEqual(post.read(*birth), pre.read(*birth))
            for tick in (0, 1, 3):
                shot = limb.transported[tick]
                self.assertEqual(sum(shot.read(receiver, q) for q in camera.neighbors[receiver]),
                                 CHARGE_THIRDS[shot.stocks[receiver]])
            self.assertTrue(any(Fraction(v).denominator > 1 for v in limb.transported[1].flux.values()))
        self.assertEqual(observed, {(d, -d, (coin, -2)): Fraction(1, 4) for coin in (0, 1) for d in (0, -3)})
        # Only the strict primary reading selects a recorded herald. The quiet
        # rank-25 primary reading precedes the separate, refused cut-2 offer.
        matched = sum(w for (formation, _, _collar), w in observed.items() if formation == raw[birth][-1])
        self.assertEqual(matched, Fraction(1, 2))
        self.assertFalse(any(run.blank[0].flux.values()))
        missing = next(e for e, v in raw.items() if v[0] is None)
        with self.assertRaises(KeyError):
            run.blank[0].read(*missing)

    def test_primary_zero_distinguishes_neither_grant_nor_refusal(self):
        refused, granted = terminal_controls()
        self.assertEqual((refused["sender"], refused["peer"], refused["birth_rank"], refused["primary_rank"]),
                         (1557806313, 1557806315, 16, 25))
        self.assertEqual((granted["sender"], granted["peer"], granted["birth_rank"], granted["primary_rank"]),
                         (1557804777, 1557804779, 22, 23))
        for case in (refused, granted):
            self.assertEqual((case["primary_status"], case["primary_outward_thirds"]), ("quiet", 0))
        self.assertEqual(refused["terminal_status"], "lost_exclusive_sibling_reservation")
        self.assertIsNone(refused["booked_idle_comparison"])
        self.assertEqual(granted["terminal_status"], "acquired")
        self.assertEqual(granted["settled_thirds"], [-3, 1])
        self.assertEqual(granted["booked_idle_comparison"],
                         {"slot": 1, "outward_after_exchange": 4, "outward_after_inverse": 0})

    def test_catalogue_original_lower_booking_against_all_other_heralds(self):
        c = catalogue_camera()
        source, held = CATALOGUE
        r = CATALOGUE_RECEIVER
        run = source_runs(c, CATALOGUE, (source, r))
        self.assertIsNone(c.births[CATALOGUE].archived_change)
        self.assertEqual(c.births[CATALOGUE].rank, 1)
        self.assertEqual(len(c.neighbors[source]), 3)
        self.assertEqual(len(c.neighbors[r]), 3)
        lower = Fraction()
        for branch in run.limbs:
            charge = -3 if branch.charged_at_birth == source else 0
            if charge:
                lower += branch.amplitude**2
            for t, before in branch.parked.items():
                after = branch.transported[t]
                for p, x, y in ((source, charge, 0), (r, 0, charge), (held, -3-charge, -3-charge)):
                    self.assertEqual(sum(before.read(p, q) for q in c.neighbors[p]), x)
                    self.assertEqual(sum(after.read(p, q) for q in c.neighbors[p]), y)
                self.assertEqual([CHARGE_THIRDS[after.stocks[p]] for p in run.references], [1, 1, 1])
        self.assertEqual(lower, Fraction(1, 2))

    def test_rejects_non_native_route_and_unbalanced_flux(self):
        c = source_camera()
        unwritten = next(iter(c.physical_neighbors[PRIMARY[0]] - c.neighbors[PRIMARY[0]]))
        with self.assertRaisesRegex(ValueError, "Invalid booked route"):
            source_runs(c, PRIMARY, (PRIMARY[0], unwritten), waits=(0,))
        with self.assertRaisesRegex(ValueError, "Missing authenticated strict birth"):
            source_runs(c, (1557806313, 1557806315), (1557806313,), waits=(0,))
        with self.assertRaisesRegex(ValueError, "distinct reachable"):
            source_runs(c, PRIMARY, (PRIMARY[0],), references=(PRIMARY[0],) * 3)
        refs, stocks, flux = balanced_preparation(c, PRIMARY, PRIMARY[:1])
        stocks[refs[0]] = 0
        with self.assertRaisesRegex(ValueError, "Absolute flux"):
            capture(c, ElectricField(c.edges, flux), stocks)


if __name__ == "__main__":
    unittest.main()
