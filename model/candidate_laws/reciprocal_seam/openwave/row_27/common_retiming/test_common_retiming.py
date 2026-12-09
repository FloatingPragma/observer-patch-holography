"""Regressions of the common re-timing test: receipts, the reader, the setting key and the two exact statements."""

import copy
import hashlib
import json
import random
import unittest
from math import pi, sin

import numpy as np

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

    def replay_refused(self, message, **changed):
        with self.assertRaises(ValueError) as caught:
            source_map.replay(**changed)
        self.assertIn(message, str(caught.exception))

    def reader_refused(self, message, **changed):
        with self.assertRaises(ValueError) as caught:
            source_map.reader_check(**changed)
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
        self.refused("the recovered factor differs from the planted one", observations=changed)

    def test_a_common_factor_needs_hands_and_light_at_one_factor(self):
        # Light at a third of the rate and hands at one half: each reader changes, and no one factor covers both.
        changed = copy.deepcopy(self.observations)
        light = self.record(changed, "planted_common", "test")["light"]
        for name, late in (("far", 18), ("near", 36), ("near_held", 39)):
            light[name]["return_landmark"] = late
        reading = experiment.read_all(changed)[self.token("planted_common")]
        self.assertEqual(reading["light"]["factor"], [1 / 3, 1 / 3])
        self.assertEqual(reading["verdict"], "mixed")

    def test_the_name_rests_on_the_calibration_records(self):
        # Every withheld record of every test preparation is replaced by the one of its reference preparation.
        changed = copy.deepcopy(self.observations)
        for names in changed["comparisons"].values():
            reference, test = (changed["records"][names[role]] for role in ("reference", "test"))
            for mine, theirs in zip(test["hands"], reference["hands"], strict=True):
                visits = {v["landmark"]: v for v in theirs["visits"]}
                mine["visits"] = [copy.deepcopy(visits[v["landmark"]]) if v["landmark"] in (8, 15) else v for v in mine["visits"]]
            test["light"]["near_held"] = copy.deepcopy(reference["light"]["near_held"])
            test["tag"] = copy.deepcopy(reference["tag"])
        before, after = experiment.read_all(self.observations), experiment.read_all(changed)
        for token, reading in before.items():
            self.assertEqual(after[token]["verdict"], reading["verdict"])
            self.assertEqual(after[token]["light"], reading["light"])
            for row, other in zip(reading["hands"], after[token]["hands"], strict=True):
                self.assertEqual([row.get("factor"), row["visibility_test"], row["generator_changed"]],
                                 [other.get("factor"), other["visibility_test"], other["generator_changed"]])
        self.assertEqual(sum(r["tag_split"] for r in before.values()), 4)
        self.assertEqual(sum(r["tag_split"] for r in after.values()), 0)

    def test_the_hand_factor_at_three_resolutions(self):
        resolution = stored("result.json")["hand_factor_of_the_registered_preparations"]
        # Point values without the allowance, intervals with the declared allowance, intervals at the draw resolution.
        self.assertEqual(resolution["point_values_within"], "1e-11")
        self.assertTrue(3e-8 < resolution["allowance_interval_within"] < 5e-8)
        self.assertTrue(0.1 < resolution["draw_interval_within"] < 0.12)

    def test_a_refused_query_and_a_parity_above_one_half_are_rejected(self):
        changed = copy.deepcopy(self.observations)
        parity = self.record(changed, "source", "test")["hands"][3]["visits"][1]["parity"]
        parity["odd"], parity["refused"] = parity["odd"] - 0.1, 0.1
        self.refused("a refused query entered a reading", observations=changed)
        changed = copy.deepcopy(self.observations)
        for visit in self.record(changed, "source", "test")["hands"][3]["visits"]:
            visit["parity"] = {"odd": 1, "even": 0, "refused": 0}
            visit["stock"] = list(self.record(changed, "source", "test")["hands"][3]["visits"][0]["stock"])
        self.refused("a parity above one half lies outside the hand rule", observations=changed)

    def test_a_visible_hand_without_a_moved_share_is_rejected(self):
        # A hand with parity 1/2 whose stock never moves would fit a rate of zero and divide by it.
        changed = copy.deepcopy(self.observations)
        hand = self.record(changed, "source", "reference")["hands"][3]
        for visit in hand["visits"]:
            visit["stock"] = list(hand["visits"][0]["stock"])
        self.refused("a visible hand shows no moved share at the calibration visit", observations=changed)

    def test_the_parity_query_separates_a_changed_generator(self):
        # Without the parity readings of the dwelled copies, the detuned hand reads as a slowed hand.
        changed = copy.deepcopy(self.observations)
        for hand in self.record(changed, "planted_detuning", "test")["hands"]:
            for visit in hand["visits"][1:]:
                visit["parity"] = copy.deepcopy(hand["visits"][0]["parity"])
        self.assertEqual(experiment.read_all(changed)[self.token("planted_detuning")]["verdict"], "hand rate only")
        self.refused("a verdict differs from the setting", observations=changed)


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
        changed["salt"] = "0" * 32
        self.refused("a comparison name is no salted digest", key=changed)

    def test_changed_planted_values_in_the_key_are_rejected(self):
        for kind, field, value, message in (("planted_common", "factor", 0.25, "the recovered factor differs from the planted one"),
                                            ("planted_hand_rate", "factor", 0.25, "the recovered factor differs from the planted one"),
                                            ("planted_reply_wait", "wait", 3, "the recovered wait differs from the planted one")):
            changed = copy.deepcopy(self.key)
            changed["comparisons"][self.token(kind)]["setting"][field] = value
            self.refused(message, key=changed)
            self.reader_refused(f"the setting key plants another {field} than the source map", key=changed)
        # With the source map changed alike, the records themselves refuse the planted value.
        for kind, field, value, planted in (("planted_common", "factor", 0.25, {"cadence": 4}),
                                            ("planted_detuning", "detuning", 0.5, {"detuning": 0.5})):
            key, acquired = copy.deepcopy(self.key), copy.deepcopy(self.source_map)
            key["comparisons"][self.token(kind)]["setting"][field] = value
            if kind == "planted_common":
                key["comparisons"][self.token("planted_hand_rate")]["setting"][field] = value
            acquired["design"]["planted"].update(planted)
            self.reader_refused("the test record differs from the replay of its setting", key=key, acquired=acquired)

    def test_the_four_orientations_and_the_loop_pair_are_bound_by_no_record(self):
        # The reader records of the four orientations are equal entry for entry, and so are the loop pair and a null pair.
        # An exchange of these key rows changes no record; the source map binds the orientations through the wave digests.
        arms = self.source_map["arms"]
        for placement in ("reference", "source"):
            for signs in ("0,0", "0,1", "1,0"):
                for part in ("hands", "tag", "tag_held_one_update", "pair_stocks"):
                    self.assertEqual(arms[f"{signs}|{placement}"][part], arms[f"1,1|{placement}"][part])
            self.assertEqual(len({arms[f"{s}|{placement}"]["wave_sha256"] for s in ("0,0", "0,1", "1,0", "1,1")}), 4)
        self.assertEqual(self.record(self.observations, "loop_source", "test"), self.record(self.observations, "null", "test"))
        changed = copy.deepcopy(self.key)
        loop, null = self.token("loop_source"), self.token("null")
        changed["comparisons"][loop], changed["comparisons"][null] = changed["comparisons"][null], changed["comparisons"][loop]
        self.assertEqual(source_map.reader_check(key=changed), 26)

    def test_another_schema_or_a_setting_of_a_registered_preparation_is_rejected(self):
        for name in ("key", "observations"):
            changed = copy.deepcopy(getattr(self, name))
            changed["schema"] = "oph.row27.common-retiming.other.v1"
            self.refused("another schema of the observations or the setting key", **{name: changed})
            self.reader_refused("another schema of the observations or the setting key", **{name: changed})
        changed = copy.deepcopy(self.key)
        changed["comparisons"][self.token("null")]["setting"] = 0
        self.reader_refused("the setting key gives a registered preparation a setting", key=changed)

    def test_a_renamed_or_added_record_is_rejected(self):
        changed = copy.deepcopy(self.observations)
        names = changed["comparisons"][self.token("source")]
        changed["records"]["0123456789abcdef"] = changed["records"].pop(names["test"])
        names["test"] = "0123456789abcdef"
        self.refused("a record name is no salted digest of its comparison", observations=changed)
        changed = copy.deepcopy(self.observations)
        changed["records"]["0123456789abcdef"] = copy.deepcopy(self.record(changed, "null", "test"))
        self.refused("a record belongs to no comparison", observations=changed)

    def test_a_changed_reference_record_or_allowance_is_rejected(self):
        changed = copy.deepcopy(self.observations)
        hand = self.record(changed, "source", "reference")["hands"][3]
        hand["visits"][1]["stock"] = list(hand["visits"][2]["stock"])
        self.refused("the reference record is no acquired reference arm", observations=changed)
        changed = copy.deepcopy(self.observations)
        changed["allowance"] = 1e-3
        self.refused("another allowance than the declared one", observations=changed)
        self.reader_refused("the observations declare another booking or allowance", observations=changed)

    def test_records_the_scoring_does_not_read_are_bound_by_the_replay(self):
        def first_return(record):
            record["light"]["far"]["first_return"] = "1/243"

        def receiver(record):
            record["light"]["near"]["receiver_landmark"] = 5

        def ports(record):
            record["tag"]["sender_ports"] = {"-1/3 0 1/3": 1}

        def withheld(record):
            stock = record["hands"][3]["visits"][3]["stock"]
            stock[1], stock[4] = stock[1] + 0.05, stock[4] - 0.05

        for kind, role, edit in (("source", "test", first_return), ("null", "test", receiver), ("source", "test", ports),
                                 ("source", "reference", ports), ("planted_common", "test", withheld),
                                 ("planted_hand_rate", "test", withheld), ("planted_reply_wait", "test", withheld),
                                 ("planted_detuning", "test", withheld)):
            changed = copy.deepcopy(self.observations)
            edit(self.record(changed, kind, role))
            experiment.run(observations=changed)
            self.reader_refused(f"the {role} record differs from the replay of its setting", observations=changed)

    def test_the_exterior_neighbour_reads_a_vacancy_only_beside_the_moved_vacancy(self):
        # The reader keeps the moved share. The outcome that changes is a vacancy on the neighbour's own owner.
        for orientation in ("0,0", "0,1", "1,0", "1,1"):
            for kind in ("null", "source"):
                hand = self.record(self.observations, kind, "test", orientation)["hands"][0]
                vacancy = {v["landmark"]: v["stock"][0] for v in hand["visits"]}
                expected = {0: 0, 8: 0.25, 12: 0.5, 15: 0.6913417162} if kind == "source" else dict.fromkeys(vacancy, 0)
                for n, value in expected.items():
                    self.assertAlmostEqual(vacancy[n], value, places=9)
        # A double read where the neighbour read a vacancy, changed alike in the source map: the reader and the
        # scoring accept it, and the replay of the source map refuses it.
        observations, acquired = copy.deepcopy(self.observations), copy.deepcopy(self.source_map)
        for holder in (self.record(observations, "source", "test"), acquired["arms"]["1,1|source"]):
            for visit in holder["hands"][0]["visits"]:
                visit["stock"][0], visit["stock"][6] = visit["stock"][6], visit["stock"][0]
        experiment.run(observations=observations, source_map=acquired)
        self.replay_refused("a hand reading differs", acquired=acquired, observations=observations)
        self.reader_refused("the test record differs from the replay of its setting", observations=observations)

    def test_changed_counts_and_gains_of_the_source_map_are_rejected(self):
        for path, value, message in ((("design", "load_gain"), 5, "another load gain or booking"),
                                     (("light", "distinct_transcripts"), 2, "more than one transcript or response table"),
                                     (("superposition", "distinct_tables"), 3, "more than one transcript or response table"),
                                     (("electric_loop", "birth_seams_on_the_loop"), [], "the birth seams on the loop differ"),
                                     (("load_interferometer", "split"), "pi/4", "another load interferometer"),
                                     (("region", "rim"), 95, "the region of the source map differs"),
                                     (("superposition", "prepared_fields"), 26, "another number of prepared fields"),
                                     (("collider", "revision"), "0" * 40, "another Collider than the acquisition")):
            changed = copy.deepcopy(self.source_map)
            changed[path[0]][path[1]] = value
            self.replay_refused(message, acquired=changed)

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

    def test_a_dark_guard_hand_is_rejected(self):
        def dark(holder):
            holder["hands"][0] = copy.deepcopy(self.source_map["arms"]["1,1|reference"]["hands"][0])
        self.refused("the visibility of a hand does not follow the stock at the guard", **self.changed(dark))

    def test_a_changed_echo_is_rejected(self):
        # Every registered test record and the acquired transcript hold each reply one landmark late.
        observations, acquired = copy.deepcopy(self.observations), copy.deepcopy(self.source_map)
        for name, late in (("far", 7), ("near", 13), ("near_held", 14)):
            acquired["light"]["transcript"][name]["returned"] = late
            for token, row in self.key["comparisons"].items():
                if row["kind"] in ("null", "source", "loop_source"):
                    observations["records"][observations["comparisons"][token]["test"]]["light"][name]["return_landmark"] = late
        self.refused("a light record changes", observations=observations, source_map=acquired)

    def test_the_early_mark_rests_on_the_booking_of_the_comparison(self):
        for signs in ("0,0", "0,1", "1,0", "1,1"):
            held = self.source_map["arms"][signs + "|source"]["tag_held_one_update"]
            self.assertEqual([(t["current"], t["far_first"], t["far_reading"]) for t in held], [(-3, 4, "-10/2187"), (0, 4, "-1/2187")])


class LawTests(Records):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.design = cls.source_map["design"]
        cls.setting = source_map.setting(cls.design)

    def opening(self, signs=(1, 1), moved=False):
        at, schedule, donors = self.setting[4:]
        wave = source_map.res.opening(schedule, donors, at, signs, self.design["reservoir"])
        for pair in self.design["tour"] if moved else ():
            wave = source_map.res.stroke(wave, tuple(pair), source_map.res.exchange)
        return wave

    def test_a_record_reading_of_one_dwell_has_one_frequency_on_a_coherent_word(self):
        # A seeded coherent word in three load sectors that holds two pairs of exchanged words: every stock reading
        # is a + b cos + c sin in the exposure, the parity is constant, and the one-visit hand rule fails on it.
        bond, rng = tuple(self.design["hand_bonds"][0]), np.random.default_rng(27)
        pairs = [(4, 0), (0, 4), (5, 4), (4, 5), (6, 1), (4, 4), (0, 0), (6, 0), (1, 5)]
        amplitudes = rng.normal(size=len(pairs)) + 1j * rng.normal(size=len(pairs))
        amplitudes /= np.linalg.norm(amplitudes)
        wave = {source_map.res.seal({bond[0]: a, bond[1]: b}, {source_map.res.edge(*bond): electric.CHARGE_THIRDS[a]}, ()): amp
                for (a, b), amp in zip(pairs, amplitudes, strict=True)}
        self.assertEqual(len(wave), len(pairs))
        angles = np.linspace(0.1, 6.0, 17)
        visits = [source_map.hand_visit(wave, bond, theta) for theta in angles]
        basis = np.stack([np.ones_like(angles), np.cos(angles), np.sin(angles)], axis=1)
        readings = np.array([v["stock"] for v in visits])
        residual = readings - basis @ np.linalg.lstsq(basis, readings, rcond=None)[0]
        self.assertLess(np.abs(residual).max(), 1e-11)
        self.assertGreater(np.ptp(readings, axis=0).max(), 0.05)
        self.assertLess(np.ptp([v["parity"]["odd"] for v in visits]), 1e-11)
        prepared, quarter = source_map.hand_visit(wave, bond, 0), source_map.hand_visit(wave, bond, pi / 2)
        self.assertGreater(abs(experiment.moved(quarter, prepared) - 2 * prepared["parity"]["odd"] * sin(pi / 4) ** 2), 0.05)

    def test_a_birth_bond_lies_outside_the_hand_rule(self):
        # On the seam of a birth the prepared word is odd under the exchange: parity one and no moved stock.
        for moved in (False, True):
            wave = self.opening(moved=moved)
            for bond in self.design["births"]:
                prepared = source_map.hand_visit(wave, tuple(bond), 0)
                for n in (0, 8, 12, 15):
                    visit = source_map.hand_visit(wave, tuple(bond), n * pi / 24)
                    self.assertAlmostEqual(visit["parity"]["odd"], 1, places=11)
                    self.assertAlmostEqual(experiment.moved(visit, prepared), 0, places=11)
        hand = {"bond": self.design["births"][0], "visits": [{"landmark": n, **source_map.hand_visit(self.opening(), tuple(self.design["births"][0]), n * pi / 24)}
                                                            for n in (0, 12, 8, 15)]}
        with self.assertRaisesRegex(ValueError, "a parity above one half lies outside the hand rule"):
            experiment.fit_hand(hand, 1e-9)

    def test_an_abstaining_face_step_has_more_than_one_response_table(self):
        # A changed step that skips the kick of a face of large circulation keeps the chart and is nonlinear.
        class Abstaining(electric.ElectricField):
            def _kick_faces(self, step):
                for face, seams in self._faces.items():
                    circulation = sum(self.read(*edge) for edge in seams)
                    if abs(circulation) <= 4:
                        self._magnetic[face] -= step * circulation

        faces, edges = self.setting[1], self.setting[2]
        heads = [tuple(h) for h in self.design["signal_contacts"]]
        self.assertEqual(len(source_map.response_tables(edges, faces, heads, 3)), 1)
        self.assertEqual(len(source_map.response_tables(edges, faces, heads, 3, field=Abstaining)), 4)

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
        # A changed law with load gain 5 keeps the alphabet, the routing and the exchange. Every hand reading of
        # every orientation and both placements, stock and parity, stays within 1e-11.
        grid = self.source_map["load_interferometer"]["dwell_over_pi"]
        for signs in ((0, 0), (0, 1), (1, 0), (1, 1)):
            for moved in (False, True):
                wave = self.opening(signs, moved)
                registered = (source_map.hands(wave, self.design), source_map.stencil(wave, self.design, grid))
                name = f"{signs[0]},{signs[1]}|{'source' if moved else 'reference'}"
                self.assertEqual(registered[1], self.source_map["load_interferometer"]["return_probability"][name])
                kept = source_map.KAPPA
                try:
                    source_map.KAPPA = 5
                    changed = (source_map.hands(wave, self.design), source_map.stencil(wave, self.design, grid))
                finally:
                    source_map.KAPPA = kept
                for hand, other in zip(registered[0], changed[0], strict=True):
                    for visit, seen in zip(hand["visits"], other["visits"], strict=True):
                        for x, y in zip([*visit["stock"], visit["parity"]["odd"]], [*seen["stock"], seen["parity"]["odd"]], strict=True):
                            self.assertAlmostEqual(x, y, places=11)
                self.assertGreater(max(abs(x - y) for x, y in zip(registered[1], changed[1], strict=True)), 0.3)


if __name__ == "__main__":
    unittest.main()
