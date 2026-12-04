"""Exhaustive forward checks of complete guard fibres and their native references."""

from collections import defaultdict
from itertools import permutations, product
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference.mask import (
    conditioned_fibre,
)


def forward(contacts, stocks):
    stocks = list(stocks)
    observed = []
    for a, b in contacts:
        born = {stocks[a], stocks[b]} == {0, 2}
        observed.append(born)
        if born:
            stocks[a] = stocks[b] = 1
    return tuple(observed)


class GuardFibreTest(unittest.TestCase):
    def test_exact_fibres_and_pair_weights(self):
        rim = ((0, 1), (1, 2), (2, 3), (3, 0))
        for order in permutations(rim):
            by_mask = defaultdict(lambda: defaultdict(list))
            for stocks in product(range(3), repeat=4):
                mask = tuple(q != 1 for q in stocks)
                by_mask[mask][forward(order, stocks)].append(stocks)
            for mask, fibres in by_mask.items():
                for flags in product((False, True), repeat=len(order)):
                    if flags not in fibres:
                        with self.assertRaises(ValueError):
                            conditioned_fibre(4, order, mask, flags)
                        continue
                    reference = conditioned_fibre(4, order, mask, flags)
                    actual = fibres[flags]
                    self.assertEqual(len(actual), 2 ** reference.dimension)
                    for stocks in actual:
                        for i, root in enumerate(reference.component):
                            if mask[i]:
                                self.assertEqual(stocks[i] // 2, stocks[root] // 2 ^ reference.offset[i])
                    for a, b in product(range(4), repeat=2):
                        if mask[a] and mask[b]:
                            counts = [0] * 4
                            for stocks in actual:
                                counts[stocks[a] + stocks[b] // 2] += 1
                            weights = reference.pair_weights(a, b)
                            self.assertEqual([x * sum(weights) for x in counts],
                                             [x * len(actual) for x in weights])

    def test_quiet_after_consumption_does_not_constrain_peer(self):
        reference = conditioned_fibre(3, [(0, 1), (1, 2)], (True,) * 3, (True, False))
        self.assertEqual(reference.pair_weights(0, 2), (1, 1, 1, 1))

    def test_quiet_when_both_extreme_can_link_two_births(self):
        contacts = [(1, 2), (0, 1), (2, 3)]
        reference = conditioned_fibre(4, contacts, (True,) * 4, (False, True, True))
        self.assertEqual(reference.pair_weights(0, 2), (0, 1, 1, 0))
        self.assertEqual(reference.pair_weights(1, 2), (1, 0, 0, 1))


if __name__ == "__main__":
    unittest.main()
