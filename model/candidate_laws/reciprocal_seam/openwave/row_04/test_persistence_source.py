"""Check the charge observer against local port sums and complete paths through a birth."""

import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_04.local_visibility import SOURCE, aperture, camera_records
from model.candidate_laws.reciprocal_seam.openwave.row_04.persistence_source import (
    field_branches, localize, observer_ports, prepare, read_pointers, received_charge,
)


BOUNDARY = (1557803364, 1557803367)


class PersistenceTest(unittest.TestCase):
    def test_blind_reader_keeps_empty_single_and_nonpair_outcomes(self):
        self.assertEqual(localize([{}, {10: 1}]), ())
        self.assertEqual(localize([{5: -3}, {5: -3}]), (5,))
        self.assertEqual(localize([{9: -3, 10: -3}, {4: -3}]), (4, 9, 10))

    def test_hidden_hexagons_on_both_boundaries(self):
        # A six-cycle through a,b has a simple five-step path from a to b
        # avoiding their common edge. This enumerates paths without building a face matrix.
        inner = aperture()
        outer = aperture(halo=True)

        def detours(camera, edge):
            a, b = edge
            paths = [(a,)]
            for step in range(1, 6):
                paths = [path + (p,) for path in paths for p in camera.neighbors[path[-1]]
                         if p not in path and (p == b) == (step == 5)]
            return paths

        changed = []
        for edge, (_, first, _, _) in inner.gateways.items():
            if first >> 4 == 1 and not detours(inner, edge) and detours(outer, edge):
                changed.append(edge)
        self.assertEqual(sorted(changed), [BOUNDARY, (1557806962, 1557806974)])

    def test_repeated_waits_on_the_same_native_charge_and_two_pointer_channels(self):
        camera = aperture(halo=True)
        receiver = observer_ports(camera, camera_records(halo=True))
        for edge in (SOURCE, BOUNDARY):
            limbs = prepare(camera, edge, None)
            for tick in range(5):
                with self.subTest(edge=edge, tick=tick):
                    for limb in field_branches(limbs).values():
                        # Direct boundary sum on individual sites, independent of the flags
                        # forwarded by the named observer's versioned catalogue.
                        active = {p for p in edge if limb.field.enclosed([p]) == -3}
                        negative, origins, seal = received_charge(camera, receiver, limb.field)
                        self.assertEqual(set(negative), active)
                        self.assertEqual((len(active), origins, seal), (1, 1044, 33))
                    readings = read_pointers(camera, edge, limbs)
                    for charge, _, _ in readings.values():
                        self.assertEqual(charge, {-3: 1})
                    self.assertEqual(readings["union"][2], int(edge == SOURCE or tick == 0))
                    self.assertEqual(readings["resolved"][2], 0)
                    for limb in field_branches(limbs).values():
                        limb.field.step()


if __name__ == "__main__":
    unittest.main()
