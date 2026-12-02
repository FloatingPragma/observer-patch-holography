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
            lags = archive["first_receipts"] >> 4
            _, panels = readout.survey(lags, edges, np.diff(seals, axis=1),
                                       np.diff(transfers, axis=1), True)
            # Decode signed transfers from both endpoint receipts, independently of the sweep.
            def reported_units(stations, slots):
                words = records[:, :, stations, 4 + slots]
                return np.where(words & 16, np.where((words & 3) == 2, 1, -1), 0)

            _, a, b, sa, sb = np.array(services).T
            units = reported_units(a, sa)
            np.testing.assert_array_equal(units, -reported_units(b, sb))
            load_change = np.diff(records[..., 1].astype(int), axis=1)
            transfer_change = np.diff(units, axis=1)
            for menu in panels:
                exposed = lags[menu["receiver"]] < menu["threshold"]
                ordered = load_change[:, :, exposed]
                complete = np.concatenate((ordered, transfer_change[:, :, exposed[a] & exposed[b]]), axis=2)
                for name, readings in (("ordered_seals_and_flows", complete), ("ordered_unit_seals", ordered),
                                       ("two_unit_seal", ordered.sum(axis=1))):
                    groups, silent = {}, []
                    for source in np.flatnonzero(~exposed):
                        word = readings[source]
                        groups.setdefault(word.tobytes(), []).append(int(source))
                        if not word.any():
                            silent.append(int(source))
                    self.assertEqual(list(groups.values()), menu["classes"][name])
                    self.assertEqual(silent, menu["silent_sources"][name])


if __name__ == "__main__":
    unittest.main()
