"""Independent density-matrix, reciprocity and observability checks."""
from itertools import permutations, product
import unittest

import numpy as np

from model.experiments.joined_seam.replay import DOUBLE, LOADS, WEAK_UP, WEAK_DOWN
from model.candidate_laws.reciprocal_seam.openwave.row_02.herald import quiet_operator
from model.candidate_laws.reciprocal_seam.openwave.row_04.free_meter import effects
from model.candidate_laws.reciprocal_seam.openwave.row_26.free_probe.experiment import PANELS, body_panel, references
from model.candidate_laws.reciprocal_seam.openwave.row_26.free_probe.phase_probe import (
    IDENTITY, joint_quarters, native_rotations, rotation, service_word, single_change,
)


class WeakProbeTests(unittest.TestCase):
    def test_changed_quiet_phase_survives_the_native_channel_extraction(self):
        size = len(LOADS)
        changed = np.array(quiet_operator(), dtype=complex)
        for i in (DOUBLE * size + WEAK_DOWN, WEAK_DOWN * size + DOUBLE):
            changed[i, i] *= -1
        native = native_rotations(changed)
        np.testing.assert_array_equal(native[1], IDENTITY)
        np.testing.assert_array_equal(native[2], np.diag([-1, -1, 1]))
        self.assertFalse(np.array_equal(joint_quarters(native[0]), joint_quarters(native[2])))

    def test_complete_probabilities_for_every_ordered_gateway_word(self):
        axes = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
        turns = [(np.eye(2) - 1j * axis) / np.sqrt(2) for axis in axes]
        weak = np.ix_([WEAK_UP, WEAK_DOWN], [WEAK_UP, WEAK_DOWN])
        meter = [[effect[weak] for effect in basis] for basis in effects()]
        joint = np.array([[[[np.kron(a, b) for b in right] for a in left]
                           for right in meter] for left in meter])
        singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
        for size in range(4):
            for slots in permutations(range(3), size):
                for loads in product(range(3), repeat=size):
                    word = tuple(zip(slots, loads, strict=True))
                    state = singlet
                    for slot, load in word:
                        gate = np.linalg.matrix_power(turns[slot], load - 1)
                        state = np.kron(gate, np.eye(2)) @ state
                    direct = np.einsum("i,...ij,j->...", state.conj(), joint, state)
                    np.testing.assert_allclose(4 * direct, joint_quarters(rotation(word)), atol=1e-13)

    def test_shared_port_coverage_and_unobserved_site_specific_gate(self):
        base = references()
        with np.load(PANELS, allow_pickle=False) as archive:
            rows = archive["rows"]
        expected = set(product(range(3), ((0, 1), (0, 2), (1, 2))))
        seen = [set(), set()]
        site_loads = []
        for s in range(len(rows)):
            for p in range(len(rows)):
                if s == p:
                    continue
                words = [service_word(body_panel(rows, s, p, a, 1), base["reverse"][p],
                                      base["primary_rows"][p]) for a in (0, 2)]
                if p == 0:
                    site_loads.append(tuple(dict(word)[1] for word in words))
                substitution = single_change(*words)
                if substitution:
                    k, a, b = substitution
                    seen[s % 2].add((k, (a, b)))
        self.assertEqual(seen, [expected, expected])
        self.assertEqual(base["neighbors"][0, 1], 3)
        self.assertCountEqual(site_loads, [(0, 0)] * 78 + [(0, 2)])

    def test_resists_missing_service_and_transposed_readout(self):
        base = references()
        with np.load(PANELS, allow_pickle=False) as archive:
            panel = body_panel(archive["rows"], 0, 1, 0, 1).copy()
        back = base["reverse"][1]
        panel[1, 4 + int(back[0])] ^= 1
        with self.assertRaisesRegex(ValueError, "reciprocal"):
            service_word(panel, back, base["primary_rows"][1])
        with self.assertRaisesRegex(ValueError, "bookings"):
            single_change(((0, 0),), ())
        self.assertFalse(np.array_equal(joint_quarters(rotation(((2, 2),))),
                                        joint_quarters(rotation(((2, 0),)))))
        self.assertTrue(np.all(joint_quarters(IDENTITY).sum(axis=(-2, -1)) == 4))


if __name__ == "__main__":
    unittest.main()
