"""Independent propagation, threshold and timing controls for the same-station wave comparison."""

from fractions import Fraction
from math import asin, cos, sin
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_29 import wave_clock as study


class WaveClockTest(unittest.TestCase):
    def test_strict_acoustic_bound_and_its_long_wave_limit(self):
        record = study.receiver_trials()
        bound = record["all_momenta_group_bound"]
        rows = np.array(bound["positive_face_offsets"])
        q_inverse = np.linalg.inv(np.array(record["small_momentum_quadratic_form"], dtype=float))
        h = float(study.STEP)
        def speed_ratio(k):
            angles = rows @ k / 2
            sine = np.sin(angles)
            total = sine @ sine
            group = h * rows.T @ (sine * np.cos(angles)) / np.sqrt(total*(1-h*h*total))
            return group @ q_inverse @ group / (h*h)

        for i in range(-8, 9):
            for j in range(-8, 9):
                if i or j:
                    k = np.array((i, j)) * np.pi/8
                    self.assertLess(speed_ratio(k), 1)
                    self.assertAlmostEqual(speed_ratio(1e-5*k), 1, places=8)
        self.assertEqual(bound["strict_remainder_coefficient"], "2/9")
        self.assertEqual(bound["sharp_squared_metric_speed"], "1/9")

    def test_group_speed_from_native_bloch_frequency(self):
        # The independent signed boundary Fourier column is fixed by the six-edge book.
        def frequency(k):
            p, q = k
            z, w = complex(cos(p), sin(p)), complex(cos(q), sin(q))
            boundary = (w/z - 1, 1 - w, w - w/z)
            return 2 * asin(float(study.STEP) * np.linalg.norm(boundary) / 2)

        records = study.receiver_trials()["directions"]
        for record in records:
            d = np.array(record["primitive_displacement"])
            k = 1e-4 * np.array([float(Fraction(t)) for t in record["relative_phase_covector"]])
            eps = 1e-8
            group = np.array([(frequency(k + eps*a) - frequency(k - eps*a))/(2*eps) for a in np.eye(2)])
            scale = np.dot(group, d) / np.dot(d, d)
            np.testing.assert_allclose(group, scale*d, atol=1e-8)
            for trial in record["trials"]:
                time = Fraction(trial["receiver_hand"]["reference_intervals"])
                predicted = Fraction(trial["wave_group_to_marker_speed_squared"])
                self.assertAlmostEqual((scale*float(time))**2, float(predicted), places=6)
        self.assertEqual([[t["wave_group_to_marker_speed_squared"] for t in r["trials"]] for r in records],
                         [["2/3", "8/3"], ["8/9", "32/9"]])

    def test_leading_signal_falls_below_floor_on_a_larger_native_torus(self):
        _, faces, edges = study.tangent(21)
        field = study.circulation_field(edges, faces.values(), faces[0, 0])
        signed = dict.fromkeys(faces, Fraction(0))
        arrivals = {}
        selected = [(r, m) for r, cutoff in zip(study.RAYS, (5, 3), strict=True) for m in range(1, cutoff+1)]
        for t in range(1, 7):
            study.magnetic_step(field, faces, signed)
            for r, m in selected:
                value = signed[(m*r[0]) % 21, (m*r[1]) % 21]
                if value:
                    arrivals.setdefault((r, m), (t, value))
        for r, m in selected:
            self.assertEqual(arrivals[r, m], study.leading_front(r, m))
            self.assertEqual(arrivals[r, m][1] < study.FLOOR, m == (5 if r == (1, -1) else 3))

    def test_released_face_stars_and_rank_49_order_reversals(self):
        stars = study.camera_star()
        self.assertEqual(len(stars["full_stars"]), 10)
        pair = stars["timed_pair"]
        self.assertEqual(pair["magnetic_and_terminal_stock"], [["-1", study.VACANT], ["-8/9", study.WEAK_UP]])
        self.assertEqual([x["reference_intervals"] for x in pair["endpoint_clocks"]], ["2", "2"])
        race = study.release_race()
        self.assertEqual(race["order_counts"]["0"], {"wave_first": 14, "tied": 1, "quiet": 4})
        self.assertEqual(race["order_counts"]["1/9"], {"wave_first": 3, "tied": 3, "marker_first": 7, "quiet": 6})
        self.assertEqual(race["order_counts"]["1"], {"marker_first": 6, "quiet": 13})
        target, = [r for r in race["receivers"] if r["face"] == 20]
        self.assertEqual((target["marker_arrival"], target["wave_arrivals"]), (8, [4, 4, 13, None]))

    def test_local_clock_reports_a_withheld_delay(self):
        rng = np.random.default_rng(103)
        for rate in (1, 2):
            hand = study.commission_hand(123, 8, rate, .375, rng)
            reading = study.read_hand(hand, 7)
            self.assertEqual(reading["owner"], 123)
            self.assertEqual(reading["pulses_per_reference_interval"], rate)
            self.assertEqual(reading["reference_intervals"], "7")
            lag = study.elapsed(*reading["event_clicks"])
            self.assertEqual(lag, 7 * rate)

    def test_covariance_ruler_predicts_held_electric_readings(self):
        counts, sigma, settings = study.neutral_range()
        self.assertEqual(counts[(0, 0)], 3)
        self.assertEqual([s["owners_with_nine_bookings"] for s in settings.values()], [233, 760])
        for data in settings.values():
            nine = data["first_complete_owner_measurements"]
            self.assertEqual(len(nine), 9)
            self.assertTrue(all(path[-1] == terminal for path, terminal, _ in nine))
            measured = np.cov(np.array([v for _, _, v in nine]).T, bias=True)
            np.testing.assert_allclose(measured, np.array(sigma.tolist(), dtype=float))
        record = study.range_transfer(counts, sigma, study.receiver_trials())
        self.assertEqual(record["sharp_squared_wavepacket_speed_per_interval"], "1/2")
        self.assertEqual(record["directed_marker_squared_speeds_per_interval"], ["3/4", "9/16"])
        self.assertEqual(record["held_whole_torus_magnetic_readings"], 486)
        bad = counts.copy()
        bad[1, 0] += 1
        bad[-1, 0] -= 1
        with self.assertRaisesRegex(ValueError, "Held signed pulse"):
            study.range_transfer(bad, sigma, study.receiver_trials())

    def test_native_finite_transfer_retains_missing_returns_and_exits(self):
        finite = study.finite_range_transfer()
        direct = []
        for panel in finite.values():
            good = []
            for corner in panel["corners"]:
                self.assertGreater(corner["valid_words_ending_outside_the_face_receivers"], 0)
                self.assertGreaterEqual(corner["unavailable_two_contact_words"], corner["missing_return_words"])
                self.assertEqual(corner["held_disagreements"]["with_missing_returns"], [0]*6)
                if corner["owners_with_missing_return"] == 0:
                    self.assertEqual(corner["held_disagreements"]["direct"], [0]*6)
                    good.append(corner["corner_offset"])
                else:
                    self.assertGreater(corner["held_disagreements"]["direct"][0], 0)
            direct.append(good)
        self.assertEqual(direct, [[], [[-2, 1], [1, -2], [1, 1]]])
        enrolled, rebooked = (p["paired_mark_and_wave_front"] for p in finite.values())
        self.assertEqual((enrolled["remote_first_changes"], enrolled["unreached_faces"], enrolled["last_first_update"]),
                         (102, 85, 16))
        self.assertEqual((rebooked["remote_first_changes"], rebooked["unreached_faces"], rebooked["last_first_update"]),
                         (395, 0, 14))
        native = enrolled["local_paired_read"]
        self.assertEqual(native["receiver_seam"], (1557806898, 1557806910))
        self.assertEqual(native["by_subcontact"][-2:], [["0", study.WEAK_UP, "3/2"], ["1/9", study.VACANT, "2"]])
        self.assertEqual(native["distributed_mark_fraction_at_first"], "1/81")

    def test_paired_contact_front_and_subcontact_clocks(self):
        counts, sigma, _ = study.neutral_range()
        record = study.paired_front(counts, sigma)
        self.assertEqual(sum(r["first_faces"] for r in record["first_change_shells"]), 126)
        for row in record["local_trials"]:
            ray = row["ray"]
            tick = len(row["by_subcontact"]) // 2
            value = Fraction(row["by_subcontact"][-1][0])
            self.assertEqual(Fraction(row["penultimate_receiver_time"]), tick - Fraction(1, 2))
            self.assertEqual(value, 9 * Fraction(row["distributed_mark_fraction_at_first"]))
            self.assertEqual(row["squared_covariance_range_front_speed"], "3" if ray == [1, -1] else "9/4")
            self.assertEqual(value >= study.FLOOR, row["translations"] == 1)
