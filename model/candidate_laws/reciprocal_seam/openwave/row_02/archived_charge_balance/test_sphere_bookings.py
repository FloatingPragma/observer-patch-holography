import unittest

import numpy as np

from .sphere_bookings import RUNS, bookings, survey


class SphereBookingsTest(unittest.TestCase):
    def test_complete_census_and_exact_clock_control(self):
        result = survey()
        self.assertEqual([v["counts"]["clocked_born_lower"] for v in result.values()], [1, 2, 11, 23])
        self.assertEqual([len(v["vacant_receiver_bookings"]) for v in result.values()], [0, 0, 0, 1])
        witness, = result["level4"]["vacant_receiver_bookings"]
        record = witness["arrival"]
        self.assertEqual((record["source"], record["birth_partner"], record["receiver"]), (3361, 3372, 3363))
        self.assertEqual((record["receiver_copy"], record["outward_increment_thirds"]), (18, 3))
        control, = witness["equal_clock_zero_net_current"]
        self.assertEqual((control["source"], control["receiver"], control["outward_increment_thirds"]), (394, 395, 0))
        for r in (record, control):
            self.assertEqual((r["chart"], r["trial"], r["exposure"], r["clock_bits"]), (30, 111, [98, 182], 4))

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
