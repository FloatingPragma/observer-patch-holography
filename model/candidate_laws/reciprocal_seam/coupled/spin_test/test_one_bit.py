import itertools
import unittest
from fractions import Fraction

import numpy as np

from model.candidate_laws.reciprocal_seam.coupled.spin_test import NATIVE_TICKS, native_equal_ticks

from model.candidate_laws.reciprocal_seam.coupled.spin_test.one_bit import (
    LOTTERY, compile_lottery, emit, instructions, vector_choice, vector_read,
    verify_menu, vertices,
)


class SharedVectorProtocolTests(unittest.TestCase):
    def test_choice_bit_and_remote_sign(self):
        axes = np.eye(3)
        shared = np.array([axes[0], -axes[1]])
        active, bit = vector_choice(axes[1], shared)
        self.assertEqual((active, bit), (1, 1))
        self.assertEqual(vector_read(axes[1], shared, bit), -1)
        active, bit = vector_choice(axes[0], shared)
        self.assertEqual((active, bit), (-1, 0))
        self.assertEqual(vector_read(axes[0], shared, bit), 1)
        self.assertEqual(vector_choice(axes[2], shared)[1], 0)  # Null tie convention.
        with self.assertRaises(ValueError):
            vector_choice(2 * axes[0], shared)
        with self.assertRaises(ValueError):
            vector_read(axes[1], shared, 2)

    def test_singlet_probability_for_independently_specified_axes(self):
        rng = np.random.default_rng(312)
        shared = rng.normal(size=(32768, 2, 3))
        shared /= np.linalg.norm(shared, axis=-1, keepdims=True)
        d = 2 ** -0.5
        axis = np.array([d, -d, 0])
        a, bits = vector_choice(axis, shared)
        counter_a, counter_bits = vector_choice(axis, -shared)
        np.testing.assert_array_equal(counter_a, -a)
        np.testing.assert_array_equal(counter_bits, bits)
        for held in (axis, -axis, *np.eye(3)):
            b = vector_read(held, shared, bits)
            # Antipodal symmetry gives both exact fair margins in the symmetrized bank.
            np.testing.assert_array_equal(vector_read(held, -shared, bits), -b)
            if abs(axis @ held) > 0.999:
                np.testing.assert_array_equal(a * b, np.sign(-axis @ held))
            else:
                self.assertAlmostEqual(float(np.mean(a*b)), -axis @ held, delta=0.024)


class FiniteInstructionProtocolTests(unittest.TestCase):
    def test_complete_one_bit_vertices_by_independent_instruction_enumeration(self):
        words = list(itertools.product((-1, 1), repeat=3))
        bank = set()
        for active, first, second in itertools.product(words, repeat=3):
            for message in itertools.product((0, 1), repeat=3):
                bank.add(tuple(active[i] * (first, second)[message[i]][j]
                               for i, j in itertools.product(range(3), repeat=2)))
        candidates = vertices()
        self.assertEqual(len(bank), 320)
        self.assertEqual({tuple(row.ravel()) for row in candidates}, bank)
        for candidate in candidates:
            active, message, held = instructions(candidate)
            np.testing.assert_array_equal(active[:, None] * held[message], candidate)
        impossible = [[1, 1, 1], [1, -1, 1], [1, 1, -1]]
        for method in (instructions, compile_lottery):
            with self.assertRaises(ValueError):
                method(impossible)

    def test_dyadic_ticket_and_sign_on_every_support_atom(self):
        d = 2 ** -0.5
        target = np.array([[d, -d, 0], [d, d, 0], [0, 0, 1]])
        bank = compile_lottery(target)
        ids, counts = bank
        self.assertLessEqual(len(ids), 10)
        self.assertEqual(sum(map(int, counts)), LOTTERY)
        joint = np.zeros((3, 3, 2, 2))
        start = 0
        for idx, n in zip(ids, counts, strict=True):
            end = start + int(n)
            for i, j, flip in itertools.product(range(3), range(3), (-1, 1)):
                a, bit, b = emit(bank, start, flip, i, j)
                self.assertIn(bit, (0, 1))
                self.assertEqual((a, bit, b), emit(bank, end-1, flip, i, j))
                self.assertEqual(a*b, vertices()[idx, i, j])
                joint[i, j, int(a > 0), int(b > 0)] += n / (2 * LOTTERY)
            start = end
        signs = np.outer([-1, 1], [-1, 1])
        np.testing.assert_allclose(joint, (1 + target[:, :, None, None] * signs)/4,
                                   rtol=0, atol=1e-10)
        report = verify_menu(np.stack([target, -target, target]))
        self.assertEqual(report["tables_checked"], 3)
        self.assertEqual(report["distinct_lotteries"], 2)
        self.assertLess(report["worst_joint_tv"], 1e-10)

    def test_native_four_outcome_distance_counts_exact_ticks(self):
        coeff = np.nextafter(-1., 0.)  # Equality occupies only draw zero.
        target = np.full((3, 3), coeff)
        bank = compile_lottery(target)
        ids, counts = bank
        expected = np.ceil(Fraction.from_float((1 + coeff) / 2) * NATIVE_TICKS)
        self.assertEqual(expected, 1)
        active_equal = np.sum((vertices()[ids] == 1) * counts[:, None, None], axis=0)
        distance = int(np.max(np.abs(2 * active_equal - expected)))
        report = verify_menu(target)
        self.assertEqual(report["maximum_equal_event_tick_gap"], distance)
        self.assertEqual(report["worst_joint_tv"], distance / NATIVE_TICKS)
        np.testing.assert_array_equal(native_equal_ticks([-1.0000000000000002, coeff, 1.0000000000000002]),
                                      [0, 1, NATIVE_TICKS])

    def test_malformed_lotteries_and_axes(self):
        for bank in (([-1], [LOTTERY]), ([0], [LOTTERY-1]), ([320], [LOTTERY]),
                     ([0, 1], [2**63+LOTTERY, 2**63]), ([0], [-1])):
            with self.assertRaises(ValueError):
                emit(bank, 0, 1, 2, 1)
        with self.assertRaises(ValueError):
            emit(([0], [LOTTERY]), 0, 1, 1.0, 1)
        with self.assertRaises(ValueError):
            emit(([0], [LOTTERY]), True, 1, 1, 1)
        for src in (np.zeros((3, 3, 2)), np.empty((0, 3, 3)), np.full((3, 3), np.nan)):
            with self.assertRaises(ValueError):
                verify_menu(src)
