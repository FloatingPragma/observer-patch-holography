"""Regressions of the source-written clock: receipts, the blind reader, refusals and the transport identity."""

import copy
import math
import random
import unittest
from fractions import Fraction

from model.candidate_laws.reciprocal_seam import electric
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from tools.strict_json import loads
from model.candidate_laws.reciprocal_seam.openwave.row_27.clock_reconstruction.check_circuit import check_projection
from . import experiment, source_map

HERE = experiment.HERE


def stored(name):
    return loads((HERE / name).read_bytes())


class ReceiptTests(unittest.TestCase):
    def test_result_and_law_replay_match_their_receipts(self):
        self.assertTrue(matches(HERE / "result.json", experiment.run()))
        self.assertTrue(matches(HERE / "law-replay.json", source_map.run()))

    def test_observations_carry_no_setting(self):
        rows = stored("observations.json")["cohorts"]
        self.assertEqual(len(rows), 96)
        for row in rows:
            self.assertEqual(set(row), {"id", "cohort", "owner", "role", "initial", "final"})
            self.assertEqual((set(row["initial"]), set(row["final"])), ({"flux", "phase"}, {"flux", "phase", "phase_y"}))
        self.assertEqual(len({row["cohort"] for row in rows}), 12)

    def test_every_reading_is_the_hit_of_three_retained_outcomes(self):
        rows = {row["id"]: row for row in stored("observations.json")["cohorts"]}
        panels = stored("branches.json")["cohorts"]
        self.assertEqual(len(panels), 96)
        self.assertEqual(experiment.retained_outcomes(stored("observations.json"), stored("branches.json")), 480)
        for panel in panels:
            check_projection(panel, rows[panel["id"]], 2e-10)
        mutated = copy.deepcopy(panels[0])
        mutated["final"]["phase"][2] = 1e-9          # a refusal on an admitted query
        with self.assertRaises(ValueError):
            check_projection(mutated, rows[mutated["id"]], 2e-10)


class BlindReaderTests(unittest.TestCase):
    def setUp(self):
        self.observations, self.key, self.source_map = (stored(name) for name in ("observations.json", "scoring.json", "source-map.json"))
        self.settings = {row["id"]: row for row in self.key["cohorts"]}

    def row(self, data, arm, shot, owner, role):
        name = next(i for i, s in self.settings.items() if (s["arm"], s["shot"], s["owner"], s["role"]) == (arm, shot, owner, role))
        return next(row for row in data["cohorts"] if row["id"] == name)

    def test_each_end_reads_one_whole_link_and_the_ends_are_opposite(self):
        readings = experiment.read_blind(self.observations)
        self.assertEqual(len(readings), 24)
        for cohort in {c for c, _ in readings}:
            self.assertEqual(readings[cohort, 1]["link_thirds"][0], -readings[cohort, 66]["link_thirds"][0])
        self.assertEqual(sorted({r["link_thirds"][0] for (_, owner), r in readings.items() if owner == 1}), [-4, -3, -1, 0, 1, 3, 4])

    def test_a_reading_changed_at_one_end_breaks_the_shared_record(self):
        data = copy.deepcopy(self.observations)
        self.row(data, "clock_face_plus", 0, 66, "calibration")["final"] = dict(
            self.row(self.observations, "untouched", 0, 66, "calibration")["final"])
        with self.assertRaisesRegex(ValueError, "two ends"):
            experiment.read_blind(data)

    def test_a_withheld_singlet_of_the_other_orientation_leaves_the_forecast(self):
        data = copy.deepcopy(self.observations)
        for owner in (1, 66):
            self.row(data, "clock_face_plus", 0, owner, "held_short")["final"]["phase"] = self.row(
                self.observations, "clock_face_minus", 0, owner, "held_short")["final"]["phase"]
        with self.assertRaises(ValueError):
            experiment.score(data, self.key, self.source_map, experiment.read_blind(data))

    def test_a_moved_zero_visit_and_a_wrong_key_are_rejected(self):
        data = copy.deepcopy(self.observations)
        self.row(data, "untouched", 0, 1, "zero")["final"] = dict(self.row(self.observations, "untouched", 0, 1, "calibration")["final"])
        with self.assertRaisesRegex(ValueError, "zero-exposure"):
            experiment.read_blind(data)
        key = copy.deepcopy(self.key)
        next(s for s in key["cohorts"] if (s["arm"], s["owner"], s["role"]) == ("other_face_plus", 1, "calibration"))["outward_link_thirds"] = 1
        with self.assertRaises(ValueError):
            experiment.score(self.observations, key, self.source_map, experiment.read_blind(self.observations))

    def test_link_values_and_rate_bound(self):
        self.assertEqual(experiment.link_values(1, [-0.84, -0.83]), [1])
        self.assertEqual(experiment.link_values(66, [-0.84, -0.83]), [-1])
        self.assertEqual(experiment.link_values(1, [-0.9, -0.4]), [0, 1])
        self.assertEqual(experiment.link_values(1, [-0.7, -0.6]), [])
        small, large = (experiment.rate_bound(Fraction(x), math.pi / 2) for x in ("0.0004", "0.004"))
        self.assertTrue(0 < small < large < 0.01)
        with self.assertRaises(ValueError):
            experiment.rate_bound(Fraction("0.0004"), 2 * math.pi)

    def test_counted_banks_are_reproducible(self):
        first, second = (experiment.counted(self.observations, self.key, self.source_map) for _ in range(2))
        self.assertEqual(first, second)
        self.assertEqual((first["cohort_ends"], first["held_forecasts"], first["slowed_reference_excluded"]), (24, 48, 28))


class TransportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sphere = source_map.Sphere()
        cls.recorded = stored("source-map.json")

    def test_stock_routes_give_every_recorded_flux_change(self):
        for arm in self.recorded["arms"]:
            for word in arm["words"]:
                stocks, _ = self.sphere.cohort(arm["shot"], word["clock_word"])
                carried, restored = source_map.carried(source_map.WORDS[arm["arm"]], stocks)
                self.assertTrue(restored)
                self.assertEqual(carried, {(a, b): int(v) for a, b, v in word["seam_changes_thirds"]})

    def test_route_sum_equals_the_law_on_random_words(self):
        rng = random.Random(27640067)
        near = sorted(set(source_map.CLOCK_FACE) | set(source_map.OTHER_FACE))
        seams = [seam for seam in self.sphere.seams if set(seam) <= set(near)]
        for trial in range(200):
            lead = [rng.choice(seams)[::rng.choice((1, -1))] for _ in range(rng.randrange(0, 12))]
            closed = rng.choice(("clock_face_plus", "clock_face_minus", "other_face_plus", "backtrack"))
            word = lead + source_map.WORDS[closed] + source_map.back(lead)   # a conjugate restores every stock
            stocks, field = self.sphere.cohort(rng.randrange(64), rng.randrange(2))
            prior, before, sums = list(stocks), {seam: field.read(*seam) for seam in self.sphere.seams}, field.divergence()
            for a, b in word:
                source_map.exchange(stocks, field, a, b)
            carried, restored = source_map.carried(word, prior)
            self.assertTrue(restored and stocks == prior)
            self.assertEqual(carried, {seam: field.read(*seam) - before[seam] for seam in self.sphere.seams
                                       if field.read(*seam) != before[seam]})
            self.assertEqual(field.divergence(), sums)

    def test_an_open_word_moves_stocks_and_charge(self):
        stocks, field = self.sphere.cohort(0, 0)
        prior = list(stocks)
        source_map.exchange(stocks, field, *source_map.BOOKED)
        carried, restored = source_map.carried([source_map.BOOKED], prior)
        self.assertFalse(restored)
        self.assertEqual((carried, field.read(64, 67), field.divergence()[64]), ({(64, 67): -1}, -1, -1))

    def test_changed_calibration_is_restored_and_changes_the_written_link(self):
        table = electric.CHARGE_THIRDS
        links = [source_map.replay(self.sphere, "clock_face_plus", 0)["mounts"][0]["outward_link_thirds"]]
        for charges in source_map.CHANGED_LAWS:
            with source_map.calibration(charges):
                links.append(source_map.replay(self.sphere, "clock_face_plus", 0)["mounts"][0]["outward_link_thirds"])
        self.assertEqual((links, electric.CHARGE_THIRDS), ([1, 0, 2], table))

    def test_census_faces_and_smallest_sphere(self):
        _, faces = source_map.native_faces(self.sphere.graph, self.sphere.reverse)
        sizes = sorted(len(face) for face in faces)
        self.assertEqual((len(faces), sizes.count(5), sizes.count(6)), (162, 12, 150))
        recorded = self.recorded["census"]["spheres"]
        self.assertEqual(source_map.census(1), recorded[0])
        self.assertEqual([sum(s[name] for s in recorded) for name in ("births_with_a_face", "returns", "mounts")], [243, 969, 1938])
        changed = dict(recorded[0], rows_sha256="0" * 64)
        self.assertNotEqual(source_map.census(1), changed)

    def test_a_changed_step_of_the_collider_record_is_detected(self):
        original = (HERE / "source-map.json").read_bytes()
        arm = next(a for a in self.recorded["arms"] if a["arm"] == "clock_face_plus" and a["shot"] == 0)
        replayed = source_map.replay(self.sphere, "clock_face_plus", 0)
        self.assertEqual(replayed, arm)
        for mutate in (lambda a: a["words"][0]["ledger"][3].__setitem__("outward_after", "0"),
                       lambda a: a["mounts"][1].__setitem__("outward_link_thirds", 1),
                       lambda a: a["words"][1].__setitem__("electric_work", "1/3")):
            changed = copy.deepcopy(arm)
            mutate(changed)
            self.assertNotEqual(replayed, changed)
        self.assertEqual((HERE / "source-map.json").read_bytes(), original)


if __name__ == "__main__":
    unittest.main()
