from collections import deque
from fractions import Fraction
import json
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_13 import transfer_barrier as transfer
from model.candidate_laws.reciprocal_seam.openwave.row_13.tagged_composites import singlet


class BookedTransport(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.camera = transfer.Camera()
        cls.results = json.loads((transfer.HERE / "transfer-barrier.json").read_bytes())[
            "complete_native_transfers"
        ]

    def test_literal_moves_cannot_reach_the_receiver_one_unit_below_either_barrier(self):
        # Exhaust the physical configurations one below each proposed threshold without symmetry reduction.
        # Count internal and gateway cuts directly on the 36-bit state.
        masks = [(1 << a) | (1 << b) for a, b in self.camera.edges]
        internal = [e for e in masks if e < 1 << 12]
        gateways = [(1 << a) | (1 << b) for a, b in self.camera.edges if a // 12 != b // 12]
        local = [sum((s & e).bit_count() == 1 for e in internal) for s in range(4096)]
        for arm, case in self.results.items():
            shape = sum(1 << p for p in case["ports"])
            source = shape << 12
            threshold = case["minimum_peak_cut"] - 1
            visited, queue = {source}, deque([source])
            while queue:
                current = queue.popleft()
                for edge in masks:
                    on_edge = current & edge
                    if not on_edge or on_edge == edge:
                        continue
                    nxt = current ^ edge
                    if nxt in visited:
                        continue
                    cut = local[nxt & 4095] + local[(nxt >> 12) & 4095] + local[nxt >> 24]
                    cut += sum((nxt & e).bit_count() == 1 for e in gateways)
                    if cut <= threshold:
                        visited.add(nxt)
                        queue.append(nxt)
            self.assertNotIn(shape << 24, visited)
            self.assertEqual(len(visited), 7314 if arm == "uud" else 13503)
            self.assertLess(max((x >> 24).bit_count() for x in visited), 4)

    def test_native_full_words_reproduce_both_peak_energy_measurements(self):
        camera = self.camera
        for arm, case in self.results.items():
            state = singlet(transfer.PAIRS)
            amplitudes = {}
            for word, coefficient in state.items():
                slots = [0] * 36
                slots[12 : 12 + len(word)] = word
                for p in transfer.WEAK_PORTS[arm]:
                    slots[12 + p] = 5
                amplitudes[tuple(slots)] = coefficient
            ticks = case["mean_material_meter_by_booking"]
            peak = ticks.index(case["minimum_peak_material_mean"])
            steps = case["tag_setup"] + case["delivery"] + case["tag_sort"]
            for a, b in steps[:peak]:
                swapped = {}
                for state, coef in amplitudes.items():
                    word = list(state)
                    word[a], word[b] = word[b], word[a]
                    swapped[tuple(word)] = coef
                amplitudes = swapped
            doubled = 0
            for state, coef in amplitudes.items():
                for a, b in camera.edges:
                    word = list(state)
                    word[a], word[b] = word[b], word[a]
                    doubled += coef * coef * (16 * (bool(state[a]) != bool(state[b])) + 1)
                    doubled -= coef * amplitudes.get(tuple(word), 0)
            self.assertEqual(
                Fraction(doubled, 2 * len(amplitudes)), Fraction(case["minimum_peak_material_mean"])
            )
            self.assertTrue(case["disconnected_ticks"])
            self.assertEqual(case["receiver_charge_thirds"], 3 if arm == "uud" else 0)
