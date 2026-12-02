"""Adversarial checks on the contact coupling and the pooled exterior readout."""

import itertools
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26 import source_readout as readout


class UnitComparison(unittest.TestCase):
    def test_all_sharp_pairs_and_a_noncontractive_comparison(self):
        configurations = np.array(list(itertools.product(range(3), repeat=2)))
        contact = [(1, 0, 1, 0, 0)]
        native, _ = readout.sweep(configurations, contact, "native")
        exchange, _ = readout.sweep(configurations, contact, "exchange")
        distance = lambda rows: np.abs(rows[:, None] - rows[None, :]).sum(axis=2)
        self.assertTrue(np.all(distance(native) <= distance(configurations)))
        self.assertTrue(np.any(distance(exchange) > distance(configurations)))
        np.testing.assert_array_equal(native.sum(axis=1), configurations.sum(axis=1))

    def test_hidden_and_swapped_interventions_are_rejected(self):
        with np.load(readout.OBSERVATIONS, allow_pickle=False) as archive, np.load(readout.MIDDLE) as deposit:
            middle = deposit["rows"]
            corrupted = middle.copy()
            corrupted[:, :, 0] = 0
            with self.assertRaisesRegex(ValueError, "source or reference"):
                readout.run(archive, corrupted)
            # A different stock's matched preloads cannot certify this seam.
            seeds = archive["primary_rows"]
            schedule = readout.contacts(archive["neighbors"], archive["reverse"], seeds, middle)
            _, home, _, slot, _ = schedule[0]
            corrupted = middle.copy()
            corrupted[0, home, 4 + slot] ^= 16
            with self.assertRaisesRegex(ValueError, "Reciprocal material"):
                readout.sweep(middle[..., 0], schedule, "native", corrupted)

    def test_exterior_partition_from_emitted_seals_and_words(self):
        # This reader never evolves the sharp stocks. It identifies sources
        # directly from the signed receipt words held by exposed endpoint pairs.
        with np.load(readout.OBSERVATIONS, allow_pickle=False) as archive, np.load(readout.MIDDLE) as deposit:
            records = np.stack((archive["rows"][0, :, 0], deposit["rows"], archive["rows"][0, :, 1]), axis=1)
            base = archive["primary_rows"]
            services = readout.contacts(archive["neighbors"], archive["reverse"], base, records)
            edges = np.array([(a, b) for _, a, b, _, _ in services])
            seals, transfers = readout.sweep(records[..., 0], services, "native")
            # Observer 13 owns the pre-existing source experiment's ranging apparatus.
            lags = (archive["first_receipts"] >> 4)[13]
            _, panels = readout.survey(lags[None, :], edges, np.diff(seals, axis=1),
                                       np.diff(transfers, axis=1), True)
            for menu in panels:
                exposed = set(map(int, np.flatnonzero(lags < menu["threshold"])))
                groups = {}
                for source in range(len(base)):
                    if source in exposed:
                        continue
                    words = []
                    for arm in records[source]:
                        signed = []
                        for _, a, b, sa, sb in services:
                            if a in exposed and b in exposed:
                                pair = []
                                for word in (arm[a, 4 + sa], arm[b, 4 + sb]):
                                    pair.append((1 if word & 3 == 2 else -1) if word & 16 else 0)
                                self.assertEqual(pair[0], -pair[1])
                                signed.append(pair[0])
                        words.append([int(arm[i, 1]) for i in sorted(exposed)] + signed)
                    contrast = tuple(int(v) for v in np.diff(words, axis=0).flat)
                    groups.setdefault(contrast, []).append(source)
                self.assertEqual(list(groups.values()), menu["classes"]["ordered_seals_and_flows"])


if __name__ == "__main__":
    unittest.main()
