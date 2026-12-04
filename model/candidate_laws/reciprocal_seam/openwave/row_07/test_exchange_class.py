"""Independent sign enumeration and a label-order control for the exchange chamber."""

import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_07.exchange_class import Chamber, RING, SPUR, pair, routes


class ExchangeClassTests(unittest.TestCase):
    def test_all_flat_real_signs(self):
        chamber = Chamber(RING, RING[1], SPUR)
        chords = {edge: 1 << i for i, edge in enumerate(chamber.chords)}

        def bits(walk):
            mask = 0
            for a, b in zip(walk, walk[1:]):
                mask ^= chords.get(pair(a, b), 0)
            return mask

        squares = [bits(walk) for walk in chamber.squares]
        paths = {name: bits(walk) for name, walk in routes().items()}
        observed = []
        for choice in range(1 << len(chords)):
            if any((choice & square).bit_count() % 2 for square in squares):
                continue
            signs = {name: (choice & walk).bit_count() % 2 for name, walk in paths.items()}
            exchange, winding = signs["junction_exchange"], signs["one_core_winding"]
            self.assertEqual(signs["ring_exchange"], exchange ^ winding)
            self.assertEqual(signs["reverse_ring_exchange"], exchange ^ winding)
            self.assertEqual(signs["matched_reference"], 0)
            self.assertEqual(signs["two_junction_exchanges"], 0)
            observed.append((exchange, winding))
        self.assertCountEqual(observed, [(0, 0), (0, 1), (1, 0), (1, 1)])

    def test_wedge_sign_does_not_depend_on_address_sorting(self):
        ring = tuple(range(6))
        alternate = {p: q for p, q in zip((*RING, SPUR), (2, 5, 0, 6, 3, 1, 4), strict=True)}
        for labels in (dict(zip((*RING, SPUR), (*ring, 6), strict=True)), alternate):
            relabelled = tuple(labels[p] for p in RING)
            chamber = Chamber(relabelled, relabelled[1], labels[SPUR])
            for name, path in routes().items():
                walk = [pair(labels[a], labels[b]) for a, b in path]
                native, wedge, _, _ = chamber.meters(walk)
                self.assertEqual(native, 1)
                odd = name in {"junction_exchange", "ring_exchange", "reverse_ring_exchange"}
                self.assertEqual(wedge, -1 if odd else 1)
