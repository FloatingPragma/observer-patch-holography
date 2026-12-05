import json
from fractions import Fraction as Q
from unittest import TestCase

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer import gain_interval
from model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer import receiver_clock as receiver


class ReceiverClockTest(TestCase):
    def test_deposited_receiver_records(self):
        run = receiver.run()
        self.assertTrue(matches(receiver.RECEIPT, run))
        readings = run["directed_receiver_records"]
        self.assertEqual(len({(r["sender"], r["receiver"]) for r in readings}), 20)
        first = readings[0]
        self.assertEqual(first["signed"]["first_crossings"], [5, 7])
        self.assertEqual(first["signed"]["elapsed_micro"], [775468, 824348])
        self.assertEqual(first["changed_signed"]["first_crossings"], [4, 4])
        self.assertEqual(run["joint_clock_coverage_at_least"], "39/40")
        self.assertEqual(run["gain_control"]["supremum_threshold_ratio"], "609/64")
        self.assertEqual(run["gain_control"]["excluded_closed_gain_interval"], ["9/20", "1/2"])

    def test_independent_comparator_gain_sweep(self):
        native = json.loads(receiver.NATIVE.read_bytes())
        survey = json.loads(receiver.SURVEY.read_bytes())
        hand = receiver.decode_bank(survey["replay"]["clock_banks"][1])
        pulses = {key: [abs(Q(row[1])) for row in native[key][0][:len(hand)]]
                  for key in ("signed", "changed_signed")}
        observed = receiver.intervals(hand, 5, 7)
        for key, series in pulses.items():
            # Each crossing predicate stays constant up to and including the
            # next endpoint. Above the largest endpoint neither detector fires.
            breakpoints = {level / factor for level in series if level for factor in (1, 10)}
            fits = []
            for threshold in breakpoints:
                first, second = receiver.first_marks(series, threshold, 10 * threshold)
                if second is not None:
                    low, high = receiver.intervals(hand, first, second)
                    if low <= observed[1] and observed[0] <= high:
                        fits.append(threshold)
            self.assertEqual(bool(fits), key == "signed")

    def test_repeated_hand_reading_has_no_resolved_phase_advance(self):
        bank = json.loads(receiver.SURVEY.read_bytes())["replay"]["clock_banks"][1]
        bank["hits"][2] = bank["hits"][1]
        with self.assertRaisesRegex(ValueError, "Clock phase lift is unresolved"):
            receiver.decode_bank(bank)

    def test_latching_threshold_and_unbounded_gain(self):
        self.assertEqual(receiver.first_marks([0, -1, 0, 1, -3], 1, 2), [1, 4])
        self.assertEqual(receiver.first_marks([0, -1, 0, 1, -3], 1, 4), [1, None])
        hand = [(i, i) for i in range(4)]
        result = receiver.gain_bound([0, Q(1), Q(3), Q(2)], hand, [10**6, 10**6])
        self.assertEqual(result["compatible_crossing_pairs"], [[1, 2, None]])
        self.assertIsNone(result["supremum_threshold_ratio"])

    def test_including_ordinary_gain_preserves_the_measured_rise(self):
        archive = json.loads(receiver.SURVEY.read_bytes())["archive"]
        rows = gain_interval.receiver_polynomials(archive, 27)
        enclosure = [gain_interval.bernstein(row, Q(1, 9), Q(1, 4)) for row in rows]
        self.assertFalse(gain_interval.excluded(enclosure, [(5, 7)], 10))
        at_control = [[row[-1]] for row in enclosure]
        self.assertTrue(gain_interval.excluded(at_control, [(5, 7)], 10))
