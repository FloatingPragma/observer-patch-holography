"""Regressions of the common re-timing test: receipts, the reader, the setting key and the two exact statements."""

import copy
import hashlib
import json
import random
import unittest
from math import pi, sin

from model.candidate_laws.reciprocal_seam import electric
from model.candidate_laws.reciprocal_seam.clocks import audit
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from tools.strict_json import loads

from . import experiment, source_map

HERE = experiment.HERE


def stored(name):
    return loads((HERE / name).read_text(encoding="utf-8"))


class Records(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.observations, cls.key, cls.source_map = (stored(name) for name in ("observations.json", "scoring.json", "source-map.json"))

    def token(self, kind, orientation="1,1"):
        return next(t for t, s in self.key["comparisons"].items() if (s["kind"], s["orientation"]) == (kind, orientation))

    def record(self, data, kind, role, orientation="1,1"):
        return data["records"][data["comparisons"][self.token(kind, orientation)][role]]

    def refused(self, message, **changed):
        with self.assertRaises(ValueError) as caught:
            experiment.run(**changed)
        self.assertIn(message, str(caught.exception))


class ReceiptTests(Records):
    def test_result_and_law_replay_match_their_receipts(self):
        self.assertTrue(matches(HERE / "result.json", experiment.run()))
        self.assertTrue(matches(HERE / "law-replay.json", source_map.replay()))

    def test_record_names_are_salted_and_carry_no_setting(self):
        self.assertEqual(len(self.observations["comparisons"]), 13)
        self.assertEqual(len(self.observations["records"]), 26)
        salt = self.key["salt"]
        for index in range(13):
            token = hashlib.sha256(f"{salt}|comparison|{index}".encode()).hexdigest()[:16]
            self.assertIn(token, self.observations["comparisons"])
        text = json.dumps(self.observations)
        for word in ("source", "planted", "null", "loop", "orientation", "kind", "wait", "detuning", salt):
            self.assertNotIn(word, text)
        for record in self.observations["records"].values():
            self.assertEqual(set(record), {"hands", "light", "tag"})

    def test_every_reading_is_a_complete_instrument(self):
        for record in self.observations["records"].values():
            for hand in record["hands"]:
                self.assertEqual([v["landmark"] for v in hand["visits"]], [0, 12, 8, 15])
                for visit in hand["visits"]:
                    self.assertEqual(len(visit["stock"]), 7)
                    self.assertAlmostEqual(sum(visit["stock"]), 1, places=11)
                    self.assertAlmostEqual(visit["parity"]["odd"] + visit["parity"]["even"], 1, places=11)
                    self.assertEqual(visit["parity"]["refused"], 0)
        broken = copy.deepcopy(self.observations)
        self.record(broken, "source", "test")["hands"][0]["visits"][1]["stock"][0] += 0.01
        self.refused("incomplete instrument", observations=broken)
        broken = copy.deepcopy(self.observations)
        del self.record(broken, "source", "test")["hands"][2]["visits"][3]
        self.refused("incomplete visits", observations=broken)

    def test_the_station_hand_is_the_registered_one(self):
        for mine, registered in ((experiment.GAP, audit.GAP), (experiment.SWING, audit.SWING), (experiment.UNIT, audit.UNIT)):
            self.assertAlmostEqual(mine, registered, places=15)


class ReaderTests(Records):
    def test_hand_forecast_after_a_half_turn_and_across_a_peak(self):
        # Rate 1.8 is identifiable at mark 12 and crosses half a turn before mark 15.
        high_rate = 1.8
        expected = sin(high_rate * 15 * experiment.STEP / 2) ** 2
        self.assertEqual(experiment.forecast_hand([1, 1], [high_rate, high_rate], 15), [expected, expected])
        low_rate = 1.4
        low, high = experiment.forecast_hand([1, 1], [low_rate, high_rate], 15)
        self.assertAlmostEqual(low, min(expected, sin(low_rate * 15 * experiment.STEP / 2) ** 2))
        self.assertEqual(high, 1)

    def test_a_dark_calibration_keeps_its_visibility_allowance(self):
        self.assertEqual(experiment.forecast_hand([0, 0.005], [1, 1], 15), [0, 0.005])

    def test_held_echo_keeps_the_uncertainty_of_both_stations(self):
        token = self.token("planted_common")
        timing = 0.05
        reading = experiment.read_all(self.observations, timing=timing)[token]
        slow, fast = reading["light"]["factor"]
        reference = self.record(self.observations, "planted_common", "reference")["light"]["near_held"]["return_landmark"]
        self.assertEqual(reading["forecasts"]["common"][-1]["forecast"],
                         [(reference - timing) / fast, (reference + timing) / slow])
        with self.assertRaisesRegex(ValueError, "echo spacing is unresolved"):
            experiment.read_all(self.observations, timing=3)

    def test_renamed_and_shuffled_records_read_alike(self):
        rng = random.Random(27)
        names = {name: f"{rng.getrandbits(64):016x}" for name in self.observations["records"]}
        tokens = {token: f"{rng.getrandbits(64):016x}" for token in self.observations["comparisons"]}
        comparisons = [(tokens[t], {role: names[n] for role, n in pair.items()}) for t, pair in self.observations["comparisons"].items()]
        records = [(names[n], r) for n, r in self.observations["records"].items()]
        rng.shuffle(comparisons)
        rng.shuffle(records)
        renamed = {**self.observations, "comparisons": dict(comparisons), "records": dict(records)}
        before, after = experiment.read_all(self.observations), experiment.read_all(renamed)
        for token, reading in before.items():
            self.assertEqual(reading, after[tokens[token]])

    def test_the_source_changes_visibility_and_no_rate(self):
        result = stored("result.json")
        rows = [row for row in result["comparisons"] if row["kind"] == "source"]
        self.assertEqual(len(rows), 4)
        for row in rows:
            self.assertEqual(row["verdict"], "contact visibility")
            self.assertTrue(row["tag_split"])
            self.assertEqual(row["visibility_changed"], [1597173359, 1597173354, 1597173349])
            self.assertEqual([row["light_factor"], row["light_wait"]], [[1.0, 1.0], [0.0, 0.0]])
            self.assertIsNone(row["hand_factors"][0])  # no factor maps a hand without visibility to one with visibility
            for low, high in row["hand_factors"][1:]:
                self.assertTrue(low <= 1 <= high and high - low < 1e-6)
            self.assertEqual([row["held"]["common"]["holds"], row["held"]["common"]["of"]], [3, 9])
            self.assertEqual(row["tag"], {"share_at_the_retimed_landmark": 0.5, "holds_the_common_forecast": False})
            self.assertAlmostEqual(row["held"]["common"]["least_miss"], 0.125, places=6)
            self.assertEqual(row["held"]["contact"], {"holds": 9, "of": 9, "least_miss": None})

    def test_every_planted_setting_is_named_and_its_value_recovered(self):
        result = stored("result.json")
        by_kind = {row["kind"]: row for row in result["comparisons"] if row["orientation"] == "1,1"}
        self.assertEqual({kind: row["verdict"] for kind, row in by_kind.items()}, experiment.EXPECTED)
        self.assertEqual(by_kind["planted_common"]["light_factor"], [0.5, 0.5])
        for low, high in by_kind["planted_common"]["hand_factors"][1:] + by_kind["planted_hand_rate"]["hand_factors"][1:]:
            self.assertTrue(low <= 0.5 <= high and high - low < 1e-6)
        self.assertEqual(by_kind["planted_reply_wait"]["light_wait"], [1.0, 1.0])
        self.assertEqual(by_kind["planted_common"]["held"]["common"]["holds"], 9)
        self.assertTrue(by_kind["planted_common"]["tag"]["holds_the_common_forecast"])
        self.assertEqual(result["draws"]["verdicts_correct"], 13)
        self.assertEqual(result["draws"]["summary"]["source"]["common"]["hold"], 12)
        self.assertGreater(result["draws"]["summary"]["source"]["common"]["least_miss"], 0.08)

    def test_a_common_factor_needs_both_readers(self):
        # With the light of the reference preparation, the planted common factor reads as a rate of the hands alone.
        changed = copy.deepcopy(self.observations)
        self.record(changed, "planted_common", "test")["light"] = copy.deepcopy(self.record(changed, "planted_common", "reference")["light"])
        token = self.token("planted_common")
        self.assertEqual(experiment.read_all(changed)[token]["verdict"], "hand rate only")
        self.refused("a verdict differs from the setting", observations=changed)

    def test_the_parity_query_separates_a_changed_generator(self):
        # Without the parity readings of the dwelled copies, the detuned hand reads as a slowed hand.
        changed = copy.deepcopy(self.observations)
        for hand in self.record(changed, "planted_detuning", "test")["hands"]:
            for visit in hand["visits"][1:]:
                visit["parity"] = copy.deepcopy(hand["visits"][0]["parity"])
        self.assertEqual(experiment.read_all(changed)[self.token("planted_detuning")]["verdict"], "hand rate only")


class KeyTests(Records):
    def test_exchanged_test_records_are_rejected(self):
        changed = copy.deepcopy(self.observations)
        a, b = (changed["comparisons"][self.token(kind)]["test"] for kind in ("source", "null"))
        changed["records"][a], changed["records"][b] = changed["records"][b], changed["records"][a]
        self.refused("the test record is no acquired arm of its setting", observations=changed)

    def test_a_changed_key_row_is_rejected(self):
        changed = copy.deepcopy(self.key)
        changed["comparisons"][self.token("source")]["kind"] = "null"
        self.refused("the test record is no acquired arm of its setting", key=changed)
        changed = copy.deepcopy(self.key)
        changed["comparisons"][self.token("source", "0,1")]["orientation"] = "1,0"
        self.assertEqual(experiment.run(key=changed)["comparisons"][0]["verdict"], "no change")  # the arms of two orientations read alike
        changed = copy.deepcopy(self.key)
        changed["salt"] = "0" * 32
        self.refused("a comparison name is no salted digest", key=changed)

    def test_a_changed_tag_or_echo_is_rejected(self):
        changed = copy.deepcopy(self.observations)
        self.record(changed, "source", "test")["tag"]["far_first_landmark"] = {"4": 1}
        self.refused("the tag record is no acquired tag of its setting", observations=changed)
        changed = copy.deepcopy(self.observations)
        self.record(changed, "source", "test")["light"]["far"]["return_landmark"] = 7
        self.refused("the light record is no acquired echo", observations=changed)

    def test_a_changed_source_map_is_rejected(self):
        changed = copy.deepcopy(self.source_map)
        changed["arms"]["1,1|source"]["energy"]["load"] = "16"
        with self.assertRaises(ValueError):
            source_map.replay(changed)
        changed = copy.deepcopy(self.source_map)
        changed["arms"]["1,1|source"]["hands"][0]["visits"][1]["stock"][0] = 0.25
        with self.assertRaises(ValueError) as caught:
            source_map.replay(changed)
        self.assertIn("a hand reading differs", str(caught.exception))


class FalsifierTests(Records):
    """Records that are changed alike in the observations and in the source map: only the stated condition can refuse them."""

    def changed(self, edit):
        observations, source = copy.deepcopy(self.observations), copy.deepcopy(self.source_map)
        for holder in (self.record(observations, "source", "test"), source["arms"]["1,1|source"]):
            edit(holder)
        return {"observations": observations, "source_map": source}

    def test_a_hand_at_another_rate_is_rejected(self):
        def slower(holder):
            visits = holder["hands"][3]["visits"]
            visits[1]["stock"] = list(visits[2]["stock"])  # the calibration visit reads as landmark 8
        self.refused("a hand changes its rate", **self.changed(slower))

    def test_a_withheld_reading_off_its_forecast_is_rejected(self):
        def moved(holder):
            visits = holder["hands"][3]["visits"]
            visits[3]["stock"] = list(visits[2]["stock"])
        self.refused("a withheld record leaves its contact forecast", **self.changed(moved))

    def test_a_parity_that_drifts_at_a_withheld_visit_is_rejected(self):
        def drift(holder):
            parity = holder["hands"][3]["visits"][2]["parity"]
            parity["odd"], parity["even"] = parity["odd"] - 0.01, parity["even"] + 0.01
        self.refused("a parity drifts along a dwell", **self.changed(drift))

    def test_equal_tag_records_are_rejected(self):
        def whole(holder):
            if "light" in holder:
                holder["tag"]["far_first_landmark"] = {"4": 1}
            else:
                holder["tag"] = holder["tag"][1:] and [{**holder["tag"][1], "probability": "1"}]
        self.refused("the tag record does not follow the stock at the guard", **self.changed(whole))

    def test_the_early_mark_rests_on_the_booking_of_the_comparison(self):
        for signs in ("0,0", "0,1", "1,0", "1,1"):
            held = self.source_map["arms"][signs + "|source"]["tag_held_one_update"]
            self.assertEqual([(t["current"], t["far_first"], t["far_reading"]) for t in held], [(-3, 4, "-10/2187"), (0, 4, "-1/2187")])


class LawTests(Records):
    def test_the_exchange_is_an_involution_with_one_frequency(self):
        table = source_map.exchange_table()
        self.assertEqual(len(table), 49)
        self.assertEqual(sum(row[3] for row in table), 42)
        for link in (-6, -3, 0, 2, 5):
            for a, b, change, _ in table:
                there = electric.swap_term(a, b, link)
                self.assertEqual(electric.swap_term(there.left, there.right, there.flux).flux, link)
                self.assertEqual(there.flux - link, change)

    def test_every_hand_reading_has_the_one_registered_rate(self):
        # moved share = visibility * sin^2(landmark * pi / 48) in all eight arms and on all four bonds
        for arm in self.source_map["arms"].values():
            for hand in arm["hands"]:
                visits = {v["landmark"]: v for v in hand["visits"]}
                visibility = 2 * visits[0]["parity"]["odd"]
                for n in (8, 12, 15):
                    self.assertAlmostEqual(experiment.moved(visits[n], visits[0]), visibility * sin(n * pi / 48) ** 2, places=10)
                    self.assertAlmostEqual(visits[n]["parity"]["odd"], visits[0]["parity"]["odd"], places=11)

    def test_the_source_meter_reads_eight_units_of_load_contrast(self):
        for signs in ("0,0", "0,1", "1,0", "1,1"):
            before, after = (self.source_map["arms"][f"{signs}|{arm}"] for arm in ("reference", "source"))
            self.assertEqual([before["energy"]["load"], after["energy"]["load"]], ["16", "24"])
            for part in ("electric", "exchange"):
                self.assertEqual(before["energy"][part], after["energy"][part])
            self.assertEqual(before["birth_link_values"], after["birth_link_values"])
            self.assertEqual([t["far_first"] for t in before["tag"]], [4])
            self.assertEqual([(t["current"], t["probability"], t["far_first"]) for t in after["tag"]], [(-3, "1/2", 3), (0, "1/2", 4)])

    def test_a_changed_load_gain_moves_the_interferometer_and_no_hand(self):
        # A changed law with load gain 5 keeps the alphabet, the routing and the exchange.
        design = self.source_map["design"]
        setting = source_map.setting(design)
        at, schedule, donors = setting[4:]
        wave = source_map.res.opening(schedule, donors, at, (1, 1), design["reservoir"])
        grid = self.source_map["load_interferometer"]["dwell_over_pi"]
        registered = (source_map.hands(wave, design), source_map.stencil(wave, design, grid))
        self.assertEqual(registered[1], self.source_map["load_interferometer"]["return_probability"]["1,1|reference"])
        kept = source_map.KAPPA
        try:
            source_map.KAPPA = 5
            changed = (source_map.hands(wave, design), source_map.stencil(wave, design, grid))
        finally:
            source_map.KAPPA = kept
        for hand, other in zip(registered[0], changed[0], strict=True):
            for visit, seen in zip(hand["visits"], other["visits"], strict=True):
                for x, y in zip(visit["stock"], seen["stock"], strict=True):
                    self.assertAlmostEqual(x, y, places=11)
        self.assertGreater(max(abs(x - y) for x, y in zip(registered[1], changed[1], strict=True)), 0.3)


if __name__ == "__main__":
    unittest.main()
