import unittest
from itertools import permutations, product

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_30.orientation_transport import (
    charged_write, native_blocks, readout, ring, selected_cycle, signed_service,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.source_readout import sweep


class TransportTest(unittest.TestCase):
    def test_opposite_rotations_put_the_entire_hop_in_the_complement(self):
        x = sp.Matrix([[0, 1], [1, 0]])
        for pair in ((member, extreme) for member in range(1, 6) for extreme in (0, 6)):
            k = signed_service(pair, (sp.pi/6, -sp.pi/6))
            self.assertEqual(k[None, 0], sp.sqrt(3)*sp.eye(2)/2)
            self.assertEqual(k[None, 1], -sp.I*x/2)
            self.assertEqual(signed_service(pair, (0, 0))[None, 0], sp.eye(2))

    def test_write_with_one_rephased_payload_fails_transfer(self):
        def rephased(left, right):
            column = charged_write(left, right)
            if (left, right) == (3, 0):
                return {label: z*(-1)**label[0] for label, z in column.items()}
            return column

        with self.assertRaisesRegex(ValueError, "Head flip lost"):
            native_blocks(rephased)

    def test_repair_sweep_reaches_common_quiet_subspace_in_any_order(self):
        edges = [(i, u, v, 0, 0) for i, (u, v) in enumerate(((0, 1), (1, 2), (2, 3), (3, 0)))]
        words = np.array(list(product(range(3), repeat=4)))
        for schedule in permutations(edges):
            settled, _ = sweep(words, schedule, "native")
            for _, u, v, _, _ in edges:
                self.assertTrue(np.all(abs(settled[:, u]-settled[:, v]) <= 1))
            again, flux = sweep(settled, edges, "native")
            np.testing.assert_array_equal(again, settled)
            self.assertFalse(flux.any())
        first, _ = sweep([2, 0, 2, 1], edges, "native")
        reverse, _ = sweep([2, 0, 2, 1], edges[::-1], "native")
        self.assertFalse(np.array_equal(first, reverse))

    def test_noncommuting_copy_and_reversal(self):
        pair = (0, 4)
        a = sp.pi/6
        copied = signed_service(pair, (a, a), copy=True)
        inverse = signed_service(pair, (-a, -a))[None, 0]
        self.assertEqual(sum(abs((inverse*m)[1, 0])**2 for m in copied.values()), sp.Rational(3, 8))
        self.assertEqual(inverse*signed_service(pair, (a, a))[None, 0], sp.eye(2))

    def test_cycle_and_full_detector_normalization(self):
        graph = [{(j-1) % 8, (j+1) % 8} for j in range(8)]
        self.assertEqual(selected_cycle(graph), list(range(8)))
        with self.assertRaisesRegex(ValueError, "No enrolled cycle"):
            selected_cycle([{1}, {0}])
        run = ring(8, np.pi/6, np.pi/3, full=True)
        self.assertEqual(run["alternating_preparation_odd_probability"], [0, .25, .75, 1, .75])
        for exposure in run["every_start_and_receiver"]:
            for name in ("coherent", "site_copied_after_each_matching"):
                p = np.array(exposure[name])
                self.assertEqual(p.shape, (8, 8))
                np.testing.assert_allclose(p.sum(axis=1), 1, atol=1e-10)

    def test_all_labelled_detections_against_local_path_sums(self):
        experiment = readout(full=True)
        homes = [1, 18, 28, 31, 30, 69, 49, 46, 64, 67, 66, 25]
        self.assertEqual(experiment["level1_enrolled_cycle"], homes)
        idle = (1, 0)
        sixth = (np.sqrt(3)/2, .5)
        third = (.5, np.sqrt(3)/2)
        for law, steps in (("ordinary", (idle, idle)), ("uniform_drive", (sixth, sixth)),
                           ("dimerized_drive", (sixth, third))):
            for start, source in enumerate(homes):
                amplitudes = {home: complex(home == source) for home in homes}
                copied = {home: float(home == source) for home in homes}
                for period, record in enumerate(experiment["rings"][law]["every_start_and_receiver"]):
                    self.assertEqual(record["periods"], period)
                    np.testing.assert_allclose(record["coherent"][start],
                                               [abs(amplitudes[h])**2 for h in homes], rtol=0, atol=6e-13)
                    np.testing.assert_allclose(record["site_copied_after_each_matching"][start],
                                               [copied[h] for h in homes], rtol=0, atol=6e-13)
                    for parity, (stay, hop) in enumerate(steps):
                        for i in range(parity, len(homes), 2):
                            left, right = homes[i], homes[(i+1) % len(homes)]
                            x, y = amplitudes[left], amplitudes[right]
                            amplitudes[left], amplitudes[right] = stay*x - 1j*hop*y, stay*y - 1j*hop*x
                            p, q = copied[left], copied[right]
                            copied[left], copied[right] = stay**2*p + hop**2*q, stay**2*q + hop**2*p


if __name__ == "__main__":
    unittest.main()
