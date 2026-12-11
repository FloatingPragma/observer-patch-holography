import unittest
import json

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.charged_wave_ranging import (
    clock_reader as clock,
)


class ClockTransfer(unittest.TestCase):
    def test_confidence_budget_requires_every_held_bank(self):
        panels = json.loads((clock.HERE / "clocks.json").read_bytes())["clock_records"]
        self.assertEqual(clock.read_all(panels)[0], 756)
        for role in ("reverse_wait", "reverse_prompt_delayed", "reverse_wait_delayed"):
            with self.subTest(role=role):
                incomplete = {name: {k: v for k, v in trials.items() if k != role}
                              for name, trials in panels.items()}
                with self.assertRaisesRegex(ValueError, "held and delayed echoes"):
                    clock.assess(incomplete)

    def test_reverse_prediction_with_distinct_clock_rates_and_unequal_legs(self):
        # A ticks twice as fast as B. The two legs take three and five B units.
        def pair(x, y):
            return (x, x), (y, y)

        scale, flight, held = clock.forecast(pair(18, 1), pair(24, 4), (6, 6))
        self.assertEqual((scale, flight, held), ((2, 2), (16, 16), (11, 11)))
        with self.assertRaises(ValueError):
            clock.forecast(pair(18, 1), pair(18, 1), (6, 6))

    def test_multi_turn_contact_and_missing_checkpoint(self):
        hand = clock.hand_counts(0, 12, 0.8, 2.91, clock.CHECKPOINTS, np.random.default_rng(42))
        lower, upper = clock.elapsed(hand, 2 * clock.CHECKPOINTS)
        self.assertLessEqual(lower, 9.6)
        self.assertGreaterEqual(upper, 9.6)
        hand["moved_and_quarter_turned"].pop()
        with self.assertRaises(ValueError):
            clock.elapsed(hand, 2 * clock.CHECKPOINTS)

    def test_invalid_quadrature_and_unresolved_turns(self):
        with self.assertRaises(ValueError):
            clock.read_hand([[clock.SHOTS, clock.SHOTS]], 2 * clock.CHECKPOINTS)
        with self.assertRaises(ValueError):
            clock.hand_counts(0, 100, 1, 0, clock.CHECKPOINTS, np.random.default_rng(42))

    def test_missing_optical_return_has_no_clock_interval(self):
        wave = json.loads((clock.HERE / "wave-records.json").read_bytes())
        row = next(
            trial for trial in wave["trials"]
            if trial["source"] == 10 and trial["source_tag"] == 1
            and trial["reply_enabled"] and trial["law"] == "native"
        )
        row["events"][-1] = None
        with self.assertRaisesRegex(ValueError, "No complete optical time comparison"):
            clock.optical_bookings(wave, 10)
