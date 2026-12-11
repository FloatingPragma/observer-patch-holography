import unittest

import numpy as np

from .sphere_bookings import RUNS, bookings, survey


class SphereBookingsTest(unittest.TestCase):
    def test_complete_census_and_exact_clock_control(self):
        result = survey()
        self.assertEqual([v["counts"]["born_lower"] for v in result.values()], [3, 20, 61, 218])
        self.assertEqual([v["counts"]["clocked_born_lower"] for v in result.values()], [1, 2, 11, 23])
        self.assertEqual([len(v["vacant_receiver_bookings"]) for v in result.values()], [0, 0, 0, 1])
        witness, = result["level4"]["vacant_receiver_bookings"]
        record = witness["arrival"]
        self.assertEqual((record["source"], record["birth_partner"], record["receiver"]), (3361, 3372, 3363))
        self.assertEqual((record["receiver_copy"], record["outward_increment_thirds"]), (18, 3))
        self.assertEqual(record["clock_bits"], 4)
        controls = witness["other_bookings_at_same_settings"]
        self.assertEqual(
            [(r["source"], r["receiver"], r["outward_increment_thirds"], r["clock_bits"]) for r in controls],
            [(394, 395, 0, 4), (490, 491, 0, 12), (754, 755, 1, 0), (3364, 3367, -1, 0)],
        )
        for r in [record, *controls]:
            self.assertEqual((r["chart"], r["trial"], r["exposure"]), (30, 111, [98, 182]))

    def test_corrupted_pointer_or_inverse_rejected(self):
        with np.load(RUNS / "level4-seed2026120113.npz") as data:
            for name, address, column, message in (
                ("primary_rows", 3361, 33, "clock clicks"),
                ("primary_rows", 3363, 37, "Receiver copy"),
                ("electric", 3363, 4, "return electric"),
            ):
                with self.subTest(field=name, column=column):
                    rows, fields = data["primary_rows"], data["electric"]
                    (rows if name == "primary_rows" else fields)[address, column] ^= 1
                    with self.assertRaisesRegex(ValueError, message):
                        bookings(rows, fields, data["neighbors"], data["reverse"], int(data["seed"]))

    def test_strict_service_and_original_custody_required(self):
        with np.load(RUNS / "level4-seed2026120113.npz") as data:
            for changes, message in (
                ([(3361, 4, 8), (3372, 6, 2)], "Strict service"),
                ([(3372, 12, 16)], "dependency ranks"),
                ([(3361, 8, 0), (3372, 12, 0)], "dependency ranks"),
                ([(1, 2, 1)], "Strict primary record"),  # Unacquired lower counts in the total.
                ([(3361, 47, 0)], "dependency certificate"),
                ([(394, 47, 0)], "dependency certificate"),
                ([(3372, 45, 1)], "Original partner detector copy"),
                ([(3372, 46, 3)], "Original partner detector copy"),
            ):
                with self.subTest(changes=changes):
                    rows = data["primary_rows"]
                    for address, column, value in changes:
                        rows[address, column] = value
                    with self.assertRaisesRegex(ValueError, message):
                        bookings(rows, data["electric"], data["neighbors"], data["reverse"], int(data["seed"]))
