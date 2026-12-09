"""Regressions of the source-written clock: receipts, the reader, the setting key and the transport identity."""

import copy
import hashlib
import json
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


class Records(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.observations, cls.key, cls.source_map = (stored(name) for name in ("observations.json", "scoring.json", "source-map.json"))
        cls.settings = {row["id"]: row for row in cls.key["cohorts"]}

    def name(self, arm, shot, owner, role):
        return next(i for i, s in self.settings.items() if (s["arm"], s["shot"], s["owner"], s["role"]) == (arm, shot, owner, role))

    def row(self, data, arm, shot, owner, role):
        wanted = self.name(arm, shot, owner, role)
        return next(row for row in data["cohorts"] if row["id"] == wanted)

    def exchanged(self, left, right, roles):
        """The observations with the readings of two preparations exchanged at both ends."""
        data = copy.deepcopy(self.observations)
        for owner in (1, 66):
            for role in roles:
                a, b = self.row(data, *left, owner, role), self.row(data, *right, owner, role)
                for epoch in ("initial", "final"):
                    a[epoch], b[epoch] = b[epoch], a[epoch]
        return data

    def score(self, observations=None, key=None, source=None):
        observations = observations or self.observations
        return experiment.score(observations, key or self.key, source or self.source_map, experiment.read_blind(observations))


class ReceiptTests(Records):
    def test_result_and_law_replay_match_their_receipts(self):
        self.assertTrue(matches(HERE / "result.json", experiment.run()))
        self.assertTrue(matches(HERE / "law-replay.json", source_map.run()))

    def test_record_names_are_salted_and_carry_no_setting(self):
        rows = self.observations["cohorts"]
        self.assertEqual(len(rows), 96)
        for row in rows:
            self.assertEqual(set(row), {"id", "cohort", "owner", "role", "initial", "final"})
            self.assertEqual((set(row["initial"]), set(row["final"])), ({"flux", "phase"}, {"flux", "phase", "phase_y"}))
        self.assertEqual(len({row["cohort"] for row in rows}), 12)

        def digest(*parts):
            return hashlib.sha256(json.dumps(list(parts), separators=(",", ":")).encode()).hexdigest()[:12]

        for name, s in self.settings.items():
            settings = ("source-written-clock", s["arm"], s["shot"], s["owner"], s["exposure_over_pi"])
            self.assertEqual(name, digest(self.key["salt"], *settings))
            self.assertNotEqual(name, digest(*settings))
            self.assertEqual(s["cohort"], digest(self.key["salt"], "cohort", s["arm"], s["shot"]))
            self.assertNotEqual(s["cohort"], digest("cohort", s["arm"], s["shot"]))

    def test_every_reading_is_the_hit_of_three_retained_outcomes(self):
        branches = stored("branches.json")
        self.assertEqual(experiment.retained_outcomes(self.observations, branches), 480)
        rows = {row["id"]: row for row in self.observations["cohorts"]}
        for field, index, value, message in (("phase", 2, 1e-9, "invalid phase outcome law"), ("flux", 0, 0.25, "invalid flux outcome law"),
                                             ("phase_y", 1, float("nan"), "invalid phase_y probability")):
            changed = copy.deepcopy(branches)
            changed["cohorts"][0]["final"][field][index] = value
            with self.assertRaisesRegex(ValueError, message):
                experiment.retained_outcomes(self.observations, changed)
        with self.assertRaisesRegex(ValueError, "observation differs from its outcome branch"):
            check_projection(branches["cohorts"][0], dict(rows[branches["cohorts"][0]["id"]], initial={"flux": 0.5, "phase": 0.5}), 2e-10)


class ReaderTests(Records):
    def test_each_end_reads_one_whole_link_and_the_ends_carry_opposite_signs(self):
        readings = experiment.read_blind(self.observations)
        self.assertEqual(len(readings), 24)
        for cohort in {c for c, _ in readings}:
            self.assertEqual(readings[cohort, 1]["link_thirds"][0], -readings[cohort, 66]["link_thirds"][0])
        self.assertEqual(sorted({r["link_thirds"][0] for (_, owner), r in readings.items() if owner == 1}), [-4, -3, -1, 0, 1, 3, 4])

    def test_renamed_and_shuffled_records_decode_alike(self):
        rng = random.Random(27640067)
        data = copy.deepcopy(self.observations)
        cohorts = {c: f"preparation-{i}" for i, c in enumerate(rng.sample(sorted({r["cohort"] for r in data["cohorts"]}), 12))}
        for i, row in enumerate(data["cohorts"]):
            row["id"], row["cohort"] = f"record-{i}", cohorts[row["cohort"]]
        rng.shuffle(data["cohorts"])
        plain, renamed = experiment.read_blind(self.observations), experiment.read_blind(data)

        def content(entry):
            return (entry["coefficient"], entry["link_thirds"], [(h["role"], h["forecast"], h["slowed_reference"]) for h in entry["held"]],
                    [(w["role"], w["change"], w["verdict"]) for w in entry["witness"]])

        self.assertEqual({(cohorts[c], owner): content(e) for (c, owner), e in plain.items()},
                         {key: content(e) for key, e in renamed.items()})

    def test_a_reading_changed_at_one_end_breaks_the_shared_record(self):
        data = copy.deepcopy(self.observations)
        self.row(data, "clock_face_plus", 0, 66, "calibration")["final"] = dict(
            self.row(self.observations, "untouched", 0, 66, "calibration")["final"])
        with self.assertRaisesRegex(ValueError, "two ends"):
            experiment.read_blind(data)

    def test_a_moved_zero_visit_is_rejected(self):
        data = copy.deepcopy(self.observations)
        self.row(data, "untouched", 0, 1, "zero")["final"] = dict(self.row(self.observations, "untouched", 0, 1, "calibration")["final"])
        with self.assertRaisesRegex(ValueError, "zero-exposure"):
            experiment.read_blind(data)

    def test_zero_visit_checks_both_phase_queries_even_at_unresolved_flux(self):
        for query in ("phase", "phase_y"):
            data = copy.deepcopy(self.observations)
            visit = self.row(data, "untouched", 0, 1, "zero")
            visit["final"].update(flux=0.9999)
            visit["final"][query] = 0.51
            self.assertEqual(experiment.reconstruct(visit["initial"], visit["final"], data["probability_allowance"]),
                             {"status": "unresolved flux displacement"})
            with self.subTest(query=query), self.assertRaisesRegex(ValueError, "zero-exposure"):
                experiment.read_blind(data)

    def test_withheld_panels_of_the_other_orientation_leave_the_forecast(self):
        data = self.exchanged(("clock_face_plus", 0), ("clock_face_minus", 0), ("held_short", "held_long"))
        with self.assertRaisesRegex(ValueError, "leaves its forecast"):
            self.score(data)

    def test_exchanged_preparations_decode_the_other_link(self):
        data = self.exchanged(("clock_face_plus", 0), ("clock_face_minus", 0), ("zero", *experiment.MOVING))
        with self.assertRaisesRegex(ValueError, "decoded link differs"):
            self.score(data)

    def test_the_witness_separates_a_changed_generator_from_the_reference(self):
        error = Fraction(str(self.observations["probability_allowance"]))
        for arm, changes in (("untouched", False), ("other_face_plus", False), ("clock_face_plus", True), ("clock_face_minus", True)):
            for role in experiment.MOVING:
                row = self.row(self.observations, arm, 0, 1, role)
                low, high = experiment.witness_change(row["initial"], row["final"], error)
                self.assertEqual(not low <= 0 <= high, changes)
        self.assertEqual(experiment.link_values(1, [-0.84, -0.83]), [1])
        self.assertEqual(experiment.link_values(66, [-0.84, -0.83]), [-1])
        self.assertEqual(experiment.link_values(1, [-0.9, -0.4]), [0, 1])
        self.assertEqual(experiment.link_values(1, [-0.7, -0.6]), [])


class KeyTests(Records):
    def test_a_changed_key_row_of_any_visit_is_rejected(self):
        for role in ("zero", "held_short", "held_long", "calibration"):
            for field, value in (("outward_link_thirds", 2), ("exposure_over_pi", [1, 4]), ("winding_on_clock_seam", -1),
                                 ("lambda", -0.25), ("source_charge_difference_thirds", 3), ("source_labels", [1, 1])):
                key = copy.deepcopy(self.key)
                next(s for s in key["cohorts"] if s["id"] == self.name("clock_face_plus", 0, 66, role))[field] = value
                # The salted name binds the exposure, and the source map binds every other field.
                message = "names another" if field == "exposure_over_pi" else "setting key disagrees"
                with self.subTest(role=role, field=field), self.assertRaisesRegex(ValueError, message):
                    self.score(key=key)

    def test_a_consistently_relabelled_key_row_is_rejected(self):
        """Key rows rewritten as other preparations with matching links and coefficients are refused."""
        fields = ("arm", "outward_link_thirds", "lambda", "winding_on_clock_seam")
        names = [self.name(arm, 0, 1, "held_short") for arm in ("gateway_return", "clock_face_plus")]
        key = copy.deepcopy(self.key)
        first, second = (next(s for s in key["cohorts"] if s["id"] == name) for name in names)
        swapped = {k: first[k] for k in fields}
        first.update({k: second[k] for k in fields})
        second.update(swapped)                       # two rows exchange their preparations and keep their names
        with self.assertRaisesRegex(ValueError, "names another"):
            self.score(key=key)
        key = copy.deepcopy(self.key)
        next(s for s in key["cohorts"] if s["id"] == names[0]).update({k: self.settings[names[1]][k] for k in fields})
        with self.assertRaisesRegex(ValueError, "one visit"):
            self.score(key=key)
        key = copy.deepcopy(self.key)
        for row in key["cohorts"]:
            if row["arm"] == "gateway_return":
                row["arm"] = "backtrack"
        with self.assertRaisesRegex(ValueError, "one visit"):
            self.score(key=key)
        key = copy.deepcopy(self.key)
        next(s for s in key["cohorts"] if s["id"] == self.name("untouched", 0, 1, "zero"))["lambda"] = -0.49
        with self.assertRaisesRegex(ValueError, "setting key disagrees"):
            self.score(key=key)

    def test_a_key_that_names_another_visit_or_end_is_rejected(self):
        for field, value, message in (("role", "held_long", "one visit"), ("owner", 66, "one visit"),
                                      ("cohort", "0" * 12, "names another")):
            key = copy.deepcopy(self.key)
            next(s for s in key["cohorts"] if s["id"] == self.name("backtrack", 0, 1, "held_short"))[field] = value
            with self.subTest(field=field), self.assertRaisesRegex(ValueError, message):
                self.score(key=key)

    def test_the_coefficient_is_the_energy_difference_of_the_two_words(self):
        for arm in self.source_map["arms"]:
            if arm["arm"] == "pair_circuit":
                continue
            link = arm["mounts"][0]["outward_link_thirds"]
            self.assertEqual(-Fraction(arm["word_energy_gap"][-1]), experiment.REFERENCE + experiment.SLOPE[1] * link)
            self.assertEqual(Fraction(arm["word_energy_gap"][0]), -experiment.REFERENCE)
            work = [Fraction(word["electric_work"]) for word in arm["words"]]
            self.assertEqual(work[0] - work[1], experiment.SLOPE[1] * link)
        source = copy.deepcopy(self.source_map)
        next(a for a in source["arms"] if (a["arm"], a["shot"]) == ("clock_face_plus", 0))["word_energy_gap"][-1] = "1/2"
        with self.assertRaisesRegex(ValueError, "energy difference"):
            self.score(source=source)

    def test_unmatched_work_a_missing_preparation_and_a_passing_control_are_rejected(self):
        source = copy.deepcopy(self.source_map)
        next(a for a in source["arms"] if (a["arm"], a["shot"]) == ("other_face_plus", 0))["words"][0]["electric_work"] = "2/3"
        with self.assertRaisesRegex(ValueError, "not matched"):
            self.score(source=source)
        source = copy.deepcopy(self.source_map)
        del next(a for a in source["arms"] if a["arm"] == "pair_circuit")["mounts"][0]["refusal"]
        with self.assertRaisesRegex(ValueError, "pair-circuit control"):
            self.score(source=source)
        cohort = self.settings[self.name("clock_face_plus", 4, 1, "zero")]["cohort"]
        observations, key = copy.deepcopy(self.observations), copy.deepcopy(self.key)
        for data in (observations, key):
            data["cohorts"] = [row for row in data["cohorts"] if row["cohort"] != cohort]
        with self.assertRaisesRegex(ValueError, "Incomplete fixed panel"):
            self.score(observations, key)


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
        for _ in range(200):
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
        source_map.exchange(stocks, field, *source_map.GATEWAY)
        carried, restored = source_map.carried([source_map.GATEWAY], prior)
        self.assertFalse(restored)
        self.assertEqual((carried, field.read(64, 67), field.divergence()[64]), ({(64, 67): -1}, -1, -1))

    def test_changed_charge_tables_are_restored_and_change_the_written_link(self):
        table = electric.CHARGE_THIRDS
        links = [source_map.replay(self.sphere, "clock_face_plus", 0)["mounts"][0]["outward_link_thirds"]]
        for charges in source_map.CHANGED_TABLES:
            with source_map.calibration(charges):
                links.append(source_map.replay(self.sphere, "clock_face_plus", 0)["mounts"][0]["outward_link_thirds"])
        self.assertEqual((links, electric.CHARGE_THIRDS), ([1, 0, 2], table))

    def test_the_booking_on_the_clock_face_runs_from_67_to_64(self):
        self.assertEqual(self.sphere.check_archive(), {"owners": 320, "acquired_bookings": 55})
        rows = self.sphere.rows
        try:
            self.sphere.rows = rows.copy()
            self.sphere.rows[67][22], self.sphere.rows[64][22] = source_map.LOST, source_map.ACQUIRED
            with self.assertRaisesRegex(ValueError, "booking on the clock face"):
                self.sphere.check_archive()
            self.sphere.rows = rows
            archived = self.sphere.archived
            self.sphere.archived = archived.copy()
            self.sphere.archived[12][3] = 0          # an idle reading on an owner without a booking
            with self.assertRaisesRegex(ValueError, "material rows do not"):
                self.sphere.check_archive()
            self.sphere.archived = archived
        finally:
            self.sphere.rows = rows

    def test_the_declared_face_step_of_the_written_loop(self):
        arm = next(a for a in self.recorded["arms"] if (a["arm"], a["shot"]) == ("clock_face_plus", 0))
        readings = source_map.declared_steps(self.sphere, arm["words"][0]["seam_changes_thirds"], steps=2)
        # One step by hand: the hexagon of area 1 turns by 6, the joined face of area 7 by 3 of its seams.
        self.assertEqual(readings, ["1", str(1 - Fraction(2, 3) - Fraction(1, 21)), "-2378/3969"])
        self.assertEqual(readings[1], "2/7")

    def test_census_faces_and_smallest_sphere(self):
        _, faces = source_map.native_faces(self.sphere.graph, self.sphere.reverse)
        sizes = sorted(len(face) for face in faces)
        self.assertEqual((len(faces), sizes.count(5), sizes.count(6)), (162, 12, 150))
        recorded = self.recorded["census"]["spheres"]
        self.assertEqual(source_map.census(1), recorded[0])
        self.assertEqual([sum(s[name] for s in recorded) for name in ("births", "births_with_a_face", "distinct_faces", "returns", "mount_checks")],
                         [302, 243, 312, 969, 1938])

    def test_a_changed_collider_record_is_rejected(self):
        self.assertEqual(len(source_map.compare(self.sphere, self.recorded)[0]), 13)
        arms = {(a["arm"], a["shot"]): i for i, a in enumerate(self.recorded["arms"])}
        plus, control = arms["clock_face_plus", 0], arms["pair_circuit", 0]
        changes = (
            ("source word", lambda r: r["arms"][plus]["words"][0]["ledger"][3].__setitem__("outward_after", "0")),
            ("source word", lambda r: r["arms"][plus]["mounts"][1].__setitem__("outward_link_thirds", 1)),
            ("source word", lambda r: r["arms"][plus]["words"][1].__setitem__("electric_work", "1/3")),
            ("source word", lambda r: r["arms"][plus]["word_energy_gap"].__setitem__(5, "0")),
            ("source word", lambda r: r["arms"][control]["mounts"][0].pop("refusal")),
            ("face step", lambda r: r["declared_face_steps"]["change_of_owner_1_reading_toward_66"]["clock_face_plus"].__setitem__(1, "2/9")),
            ("census", lambda r: r["census"]["spheres"][3].__setitem__("rows_sha256", "0" * 64)),
            ("census", lambda r: r["census"]["spheres"][1].__setitem__("mount_checks", 125)),
        )
        for message, change in changes:
            record = copy.deepcopy(self.recorded)
            change(record)
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                source_map.compare(self.sphere, record)


if __name__ == "__main__":
    unittest.main()
