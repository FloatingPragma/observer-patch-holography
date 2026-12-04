from collections import defaultdict
from fractions import Fraction
from itertools import permutations
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_13 import pairing_readout as reader


def determinant(word):
    return (-1) ** sum(a > b for i, a in enumerate(word) for b in word[i + 1 :])


def mean_three_odd(state):
    norm = sum(abs(v.real) ** 2 + abs(v.imag) ** 2 for v in state.values())
    weights = []
    for matching in reader.pairings(tuple(range(6))):
        amplitudes = state
        for a, b in matching:
            after = defaultdict(complex)
            for word, amp in amplitudes.items():
                swapped = list(word)
                swapped[a], swapped[b] = swapped[b], swapped[a]
                after[word] += amp
                after[tuple(swapped)] -= amp
            amplitudes = after
        total = sum(v.real**2 + v.imag**2 for v in amplitudes.values())
        weights.append(Fraction(int(total), 64 * int(norm)))
    return sum(weights) / len(weights)


class SingletReadout(unittest.TestCase):
    def test_literal_pair_projectors_on_a_coherent_superposition_of_two_trimers(self):
        state = defaultdict(complex)
        for a in permutations((1, 2, 3)):
            for b in permutations((1, 2, 3)):
                sign = determinant(a) * determinant(b)
                state[a + b] += sign
                state[tuple(x for pair in zip(a, b, strict=True) for x in pair)] += 1j * sign
        self.assertEqual(mean_three_odd(state), Fraction(1, 5))
        self.assertEqual(mean_three_odd({(1,) * 6: 1}), 0)
