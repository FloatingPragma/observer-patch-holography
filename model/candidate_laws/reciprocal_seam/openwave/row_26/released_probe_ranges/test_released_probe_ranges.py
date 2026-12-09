"""Regressions of the released-stock ranges: receipts, the blind reader, the setting key, the law and the family."""

import copy
import random
import re
import unittest
from fractions import Fraction as Q

import mpmath as mp

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from tools.strict_json import load
from . import conformal_family, experiment, source_map

HERE = experiment.HERE


class Records(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.observations, cls.withheld, cls.key, cls.replay, cls.transcripts, cls.source = (load(HERE / name) for name in (
            "observations.json", "withheld.json", "setting-key.json", "law-replay.json", "transcripts.json", "source-map.json"))
        cls.settings = {row["id"]: row for row in cls.key["records"]}

    def record(self, data, name, role):
        wanted = next(i for i, s in self.settings.items() if (s["name"], s["role"]) == (name, role))
        return next(row for row in data["records"] if row["id"] == wanted)

    def score(self, observations=None, withheld=None, key=None, replay=None):
        observations = observations or self.observations
        return experiment.score(observations, withheld or self.withheld, key or self.key, replay or self.replay,
                                self.transcripts, experiment.read_blind(observations))


class ReceiptTests(Records):
    def test_three_receipts_match_their_computations(self):
        self.assertTrue(matches(HERE / "result.json", experiment.run()))
        self.assertTrue(matches(HERE / "law-replay.json", source_map.run()))
        self.assertTrue(matches(HERE / "conformal-family.json", conformal_family.run()))

    def test_reader_file_carries_no_setting(self):
        rows = self.observations["records"]
        self.assertEqual(len(rows), 16)
        self.assertEqual(len(self.withheld["records"]), 24)
        names = "|".join(self.key["cohorts"])
        for row in rows:
            self.assertEqual(set(row), {"id", "cohort", "role", "standard", "outcomes"})
            self.assertRegex(row["id"], r"^[0-9a-f]{12}$")
            self.assertRegex(row["cohort"], r"^[0-9a-f]{12}$")
            self.assertIsNone(re.search(names, row["id"] + row["cohort"]))
            self.assertIn(row["standard"], (None, "reference", "contact"))
            if row["standard"] is None:
                self.assertEqual(row["role"], "calibration")
        # The observation file names no home of the source, no action and no energy.
        text = (HERE / "observations.json").read_text(encoding="utf-8")
        for owner in self.source["chamber_sites"]:
            self.assertNotIn(str(owner), text)
        for word in ("action", "energy", "packet", "amplitude", "1/8", "1/2"):
            self.assertNotIn(word, text)

    def test_renaming_and_shuffling_the_records_changes_no_reading(self):
        data = copy.deepcopy(self.observations)
        rng = random.Random(26)
        rename = {}
        for row in data["records"]:
            rename.setdefault(row["cohort"], f"{rng.getrandbits(48):012x}")
            row["cohort"], row["id"] = rename[row["cohort"]], f"{rng.getrandbits(48):012x}"
        rng.shuffle(data["records"])
        before, after = experiment.read_blind(self.observations), experiment.read_blind(data)
        self.assertEqual(before["standard_step"], after["standard_step"])
        self.assertEqual(before["second_over_first_release"], after["second_over_first_release"])
        for cohort, reading in before["cohorts"].items():
            moved = after["cohorts"][rename[cohort]]
            self.assertEqual(reading["contact_fraction"], moved["contact_fraction"])
            self.assertEqual(reading["forecasts"], moved["forecasts"])


class ReaderRefusals(Records):
    def refused(self, message, mutate):
        data = copy.deepcopy(self.observations)
        mutate(data)
        with self.assertRaisesRegex(ValueError, message):
            experiment.read_blind(data)

    def test_incomplete_station_record(self):
        self.refused("incomplete", lambda d: self.record(d, "birth", "calibration")["outcomes"].pop("00000"))

    def test_outcomes_that_are_no_probabilities(self):
        def above_one(d):
            self.record(d, "birth", "calibration")["outcomes"]["00001"] = 1.5

        def lost_weight(d):
            self.record(d, "birth", "calibration")["outcomes"]["00001"] -= 1e-6
        self.refused("no probabilities", above_one)
        self.refused("no probabilities", lost_weight)

    def test_calibration_record_off_the_line_of_the_two_standards(self):
        # Weight moved between the third and fourth station keeps the inward reading of the first release.
        def moved(d):
            outcomes = self.record(d, "complex_mixture", "calibration")["outcomes"]
            outcomes["00100"] -= 1e-3
            outcomes["01000"] += 1e-3
        self.refused("no mixture of the two standards", moved)

    def test_repeated_visit(self):
        self.refused("repeated", lambda d: d["records"].append(copy.deepcopy(self.record(d, "birth", "calibration"))))

    def test_unknown_visit(self):
        def rename(d):
            self.record(d, "birth", "calibration")["role"] = "short_inner"
        self.refused("unknown visit", rename)

    def test_held_visit_of_a_hidden_cohort(self):
        def leak(d):
            d["records"].append(copy.deepcopy(self.record(self.withheld, "birth", "held_outer")))
        self.refused("held visit", leak)

    def test_missing_standard(self):
        def drop(d):
            d["records"] = [row for row in d["records"] if row["standard"] != "contact"]

        def hide(d):
            for row in d["records"]:
                if row["standard"] == "contact" and row["role"] == "held_outer":
                    d["records"].remove(row)
        self.refused("both standards", drop)
        self.refused("misses a visit", hide)

    def test_standards_that_do_not_differ(self):
        # The parked bridge: both standards return the record of the home word.
        def parked(d):
            for row in d["records"]:
                if row["standard"] == "contact":
                    row["outcomes"] = dict(self.record(d, "reference", row["role"])["outcomes"])
        self.refused("do not differ", parked)


class ScoringTests(Records):
    def test_exchanged_mirror_pair_is_noticed(self):
        data = copy.deepcopy(self.observations)
        a, b = (self.record(data, name, "calibration") for name in ("contact_side", "mirror_side"))
        a["outcomes"], b["outcomes"] = b["outcomes"], a["outcomes"]
        with self.assertRaisesRegex(ArithmeticError, "outside the forecast"):
            self.score(observations=data)

    def test_withheld_visit_missing_from_both_the_key_and_the_data(self):
        data, key = copy.deepcopy(self.withheld), copy.deepcopy(self.key)
        missing = self.record(data, "complex_mixture", "held_outer")
        data["records"].remove(missing)
        key["records"] = [row for row in key["records"] if row["id"] != missing["id"]]
        with self.assertRaisesRegex(ValueError, "Every enrolled cohort"):
            self.score(withheld=data, key=key)

    def test_withheld_record_changed_at_fixed_station_means_is_noticed(self):
        # The joint law of the first two stations changes and every station mean stays.
        data = copy.deepcopy(self.withheld)
        outcomes = self.record(data, "complex_mixture", "held_outer")["outcomes"]
        for pattern, shift in (("00011", 1e-6), ("00000", 1e-6), ("00001", -1e-6), ("00010", -1e-6)):
            outcomes[pattern] += shift
        with self.assertRaisesRegex(ArithmeticError, "outside the forecast"):
            self.score(withheld=data)

    def test_changed_key_is_noticed(self):
        def refused(message, mutate):
            observations, withheld, key = (copy.deepcopy(x) for x in (self.observations, self.withheld, self.key))
            mutate(observations, withheld, key)
            with self.assertRaisesRegex(ValueError, message):
                self.score(observations=observations, withheld=withheld, key=key)

        def salt(_, __, key):
            key["salt"] = "00" * 16

        def release(_, __, key):
            key["roles"]["held_outer"]["packet"] = 1

        def moved(observations, withheld, _):
            row = self.record(withheld, "birth", "held_dwell")
            withheld["records"].remove(row)
            observations["records"].append(row)

        def foreign_token(_, withheld, key):
            self.record(withheld, "birth", "held_dwell")["cohort"] = key["cohorts"]["mirror_side"]["token"]

        def exchanged_tokens(observations, _, __):
            a, b = (self.record(observations, name, "calibration") for name in ("birth", "mirror_side"))
            a["cohort"], b["cohort"] = b["cohort"], a["cohort"]

        def other_word(_, __, key):
            key["cohorts"]["birth"]["mixture"] = key["cohorts"]["contact_side"]["mixture"]

        def other_home(_, __, key):
            key["contact_home"] = key["basis"][3]
        refused("salted digest", salt)
        refused("record and its setting differ", release)
        refused("held visit|wrong file", moved)
        refused("record and its setting differ", foreign_token)
        refused("record and its setting differ", exchanged_tokens)
        refused("different preparations", other_word)
        refused("different homes", other_home)

    def test_no_affine_law_of_the_weighed_energy_fits_and_the_fit_can_succeed(self):
        scoring = load(HERE / "result.json")["scoring"]
        points = [(Q(row["weighed_energy"]), Q(str(sum(row["inward_at_calibration"]) / 2))) for row in scoring["cohorts"].values()]
        miss = experiment.least_affine_miss(points)
        self.assertAlmostEqual(float(miss), scoring["least_miss_of_an_affine_law_of_the_weighed_energy"], places=9)
        self.assertGreater(miss, Q(464, 10000))
        # The same fit returns zero on readings that follow a law of the energy, and at most half a step on one outlier.
        line = [(x, Q(1, 7) - Q(3, 1000) * x) for x, _ in points]
        self.assertEqual(experiment.least_affine_miss(line), 0)
        bent = [*line[:-1], (line[-1][0], line[-1][1] + Q(1, 50))]
        self.assertGreater(experiment.least_affine_miss(bent), 0)
        self.assertLessEqual(experiment.least_affine_miss(bent), Q(1, 100))
        couplings = scoring["coupling_needed_by_an_energy_law"]
        self.assertIsNone(couplings["contact_side"])
        self.assertEqual(couplings["birth"], 0)
        self.assertAlmostEqual(couplings["side_aligned"], -couplings["side_reversed"], places=8)

    def test_draws_of_a_second_seed_resolve_the_same_fractions(self):
        drawn, held = experiment.draw(self.observations, self.withheld, seed=1312, copies=2**30)
        scoring = experiment.score(drawn, held, self.key, self.replay, self.transcripts, experiment.read_blind(drawn))
        self.assertEqual(scoring["withheld_outcomes_inside_forecast"], 384)
        for row in scoring["cohorts"].values():
            self.assertLess(row["read_contact_fraction"][1] - row["read_contact_fraction"][0], 0.06)


class LawTests(Records):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.law = source_map.Law(cls.source)
        cls.opening = source_map.herald(cls.law, cls.source)
        cls.contact = cls.source["neutral_basis"].index(cls.source["contact_home"])

    def leading(self, name, gain=None, release=1, term=None):
        source = copy.deepcopy(self.source)
        if gain is not None:
            source["benches"][name]["load_gain"] = gain
        made = source_map.bench(self.law, source, self.opening, name, term)
        return made, source_map.derivative(made, release, 2)

    def test_leading_reading_is_the_contact_projector(self):
        for name in ("held", "released"):
            _, matrix = self.leading(name)
            for i in range(4):
                for j in range(4):
                    self.assertEqual(matrix[i][j], Q(35, 2) if i == j == self.contact else 0)
            self.assertEqual(self.leading(name, release=2)[1], [[0] * 4] * 4)
        for release in (1, 2, 3):
            whole = source_map.complete_release(self.law, self.source, self.opening, release)
            self.assertEqual(whole, [[Q(35, 2) * (release == 1 and i == j == self.contact) for j in range(4)] for i in range(4)])

    def test_changed_load_coefficient_changes_the_size_alone(self):
        # The leading reading is twice the load coefficient plus 3/2: 35/2 for the registered 8.
        for gain in (0, 2, 4, 8, 16):
            self.assertEqual(self.leading("held", gain)[1][self.contact][self.contact], 2 * gain + Q(3, 2))

    def test_every_contact_generator_reads_the_home_across_the_bridge_alone(self):
        # Random diagonal functions of the two stocks on a contact, equal stocks included. For each of them the
        # exact operator is diagonal in the source word, agrees with the closed form, takes one value on the three
        # words that leave the contact home vacant, and vanishes at the second and third release.
        rng = random.Random(1312)
        for _ in range(6):
            table = {}
            for x in range(7):
                for y in range(x, 7):
                    table[x, y] = table[y, x] = Q(rng.randint(-40, 40), rng.randint(1, 6))

            def term(x, y, table=table):
                return table[x, y]
            for name in ("held", "released"):
                for release in (1, 2, 3):
                    made, matrix = self.leading(name, release=release, term=term)
                    closed = [source_map.leading_formula(self.law, word, made["live"], made["guide"], release, term=term)
                              for word in self.opening]
                    self.assertEqual([matrix[i][i] for i in range(4)], closed)
                    self.assertFalse(any(matrix[i][j] for i in range(4) for j in range(4) if i != j))
                    self.assertEqual(len({closed[i] for i in range(4) if i != self.contact}), 1)
                    if release > 1:
                        self.assertEqual(closed, [0] * 4)
            step = table[4, 0] + table[0, 4] - table[4, 4] - table[0, 0]
            _, first = self.leading("held", term=term)
            # The diagonal step of the class, one unit from the two exchange halves and one half from the blocked exchange.
            self.assertEqual(first[self.contact][self.contact] - first[0][0], step + Q(3, 2))

    def test_bookings_carry_the_stated_source_energies(self):
        table = self.replay["source_energy_under_booking"]
        self.assertEqual(table["held"], ["0", "17/2", "0", "0"])
        self.assertEqual(table["chamber"], ["51", "34", "26", "34"])
        self.assertEqual(table["released"], ["51", "85/2", "26", "34"])
        self.assertEqual(table["complete"], ["86", "86", "53", "86"])
        self.assertEqual([row[i] for i, row in enumerate(self.replay["complete_material_energy"])], table["complete"])
        self.assertEqual(self.replay["held_second_derivative_release_of_opposite_amplitudes"][self.contact][self.contact], "-33/2")

    def test_changed_wiring_and_changed_words_are_refused(self):
        source = copy.deepcopy(self.source)
        bridge = sorted([self.source["guide"][0], self.source["contact_home"]])
        source["wiring"]["contacts"].remove(bridge)
        law = source_map.Law(source)
        with self.assertRaisesRegex(ValueError, "not enrolled"):
            source_map.bench(law, source, self.opening, "held")
        with self.assertRaisesRegex(ArithmeticError, "words where"):
            source_map.bench(self.law, {**self.source, "benches": {"held": self.source["benches"]["shutter"]}}, self.opening, "held")
        with self.assertRaisesRegex(ValueError, "occupied"):
            source_map.place(self.opening[1], self.source["contact_home"])
        short = copy.deepcopy(self.source)
        short["wiring"]["homes_with_every_contact"] = self.source["chamber_sites"]
        with self.assertRaisesRegex(ArithmeticError, "contacts are complete"):
            source_map.complete_release(self.law, short, self.opening, 1)

    def test_mirror_exchange_fixes_the_exterior_records_and_a_broken_chamber_is_noticed(self):
        chamber = self.law.closure([self.opening[0]], [tuple(e) for e in self.source["chamber"]["contacts"]], 42)
        energy = [[Q(v) for v in row] for row in self.replay["complete_material_energy"]]
        made = source_map.mirror_records(self.law, self.source, self.opening, chamber, energy)
        self.assertEqual(made["mirror_homes"], [self.source["contact_home"], self.source["mirror_contact_home"]])
        broken = copy.deepcopy(chamber)
        broken["diagonal"][chamber["index"][self.opening[1]]] += 1       # the contact word, off its mirror image
        with self.assertRaisesRegex(ArithmeticError, "chamber generator"):
            source_map.mirror_records(self.law, self.source, self.opening, broken, energy)
        skewed = copy.deepcopy(energy)
        skewed[1][1] += 1
        with self.assertRaisesRegex(ArithmeticError, "source energy"):
            source_map.mirror_records(self.law, self.source, self.opening, chamber, skewed)


class FamilyTests(unittest.TestCase):
    def test_area_deficit_comes_with_outward_release(self):
        family = load(HERE / "conformal-family.json")
        positive, negative = family["members"]["-1/16"], family["members"]["1/16"]
        self.assertEqual(positive["central_einstein_uu"], "3/4")
        self.assertLess(Q(positive["area_at_matched_volume_over_flat"][1]), 1)
        self.assertLess(Q(positive["initial_inward_acceleration_at_radius"]), 0)
        self.assertGreater(float(positive["range_over_release_radius_at_central_clock"]["1"]), 1.06)
        self.assertGreater(Q(negative["area_at_matched_volume_over_flat"][0]), 1)
        self.assertLess(float(negative["range_over_release_radius_at_central_clock"]["1"]), 0.94)
        self.assertEqual(family["einstein_fluid_reading"], {"pressure_over_energy_density": "-2/3",
                                                            "active_over_energy_density": "-1", "isotropic_strain_exponent": "2"})
        self.assertEqual(family["rate_per_unit_alpha_at_the_flat_member"]["range_over_area"], "-5*t**2/(4*R**2)")

    def test_rates_at_small_contrast_and_the_separation_of_two_bodies(self):
        alpha, radius = Q(1, 4096), conformal_family.RADIUS
        low, high = conformal_family.matched_volume_area(alpha)
        self.assertAlmostEqual(float((low + high) / 2 - 1) / float(alpha), float(4 * radius**2 / 5), places=4)
        for time in (Q(1, 4), Q(1)):
            ratio = conformal_family.probe_range(alpha, radius, time) / mp.mpf(0.25)
            self.assertAlmostEqual(float((ratio - 1) * 4096), -float(time**2), places=3)
        apart = conformal_family.separation_ratio(Q(1, 16), radius, Q(1, 2), Q(1))
        self.assertLess(abs(apart - conformal_family.probe_range(Q(1, 16), radius, Q(1)) / mp.mpf(0.25)), mp.mpf(10) ** -20)

    def test_null_cone_and_curvature(self):
        cone = conformal_family.null_cone_fixes_conformal_class()
        self.assertEqual((cone["independent_conditions"], cone["free_parameters"]), (9, 1))
        centre, fluid = conformal_family.curvature()
        self.assertEqual(centre["einstein_uu"], "-12*alpha")
        self.assertEqual(fluid["pressure_over_energy_density"], "-2/3")


class ReadmeTests(Records):
    """The numbers of the record page are recomputed from the receipts."""

    def test_numbers_of_the_readme_follow_the_receipts(self):
        page = (HERE / "README.md").read_text(encoding="utf-8")
        result, family = load(HERE / "result.json"), load(HERE / "conformal-family.json")
        scoring, draws = result["scoring"], result["draws"]

        def step(bench, release, action, arm=1):
            cell = self.transcripts[bench][str(release)][action]["inward"]
            return cell[arm][arm][0] - cell[0][0][0]
        wanted = [f"{sum(result['readings']['standard_step']) / 2:.7f}"]
        for action in ("1/32", "1/8", "1/2", "1"):
            first, second, third = (step("held", k, action) for k in (1, 2, 3))
            wanted += [f"{first:.6f}", f"{second / first:.5f}" if action == "1/32" else f"{second / first:.4f}"]
            wanted += [f"{second:.6f}", f"{third:.6f}"] if action in ("1/2", "1") else []
        wanted += ["0.0000029", "0.000630", "1.5 × 10⁻¹⁰", "5.7 × 10⁻⁷"]
        self.assertAlmostEqual(step("held", 2, "1/32"), 0.0000029, places=7)
        self.assertAlmostEqual(step("held", 2, "1/8"), 0.000630, places=6)
        self.assertAlmostEqual(step("held", 3, "1/32") * 1e10, 1.5, places=1)
        self.assertAlmostEqual(step("held", 3, "1/8") * 1e7, 5.7, places=1)
        planted = [self.transcripts["planted"][str(k)]["1/32"]["inward"][0][0][0]
                   - self.transcripts["held"][str(k)]["1/32"]["inward"][0][0][0] for k in (1, 2, 3)]
        wanted += [f"{v:.6f}" for v in planted] + [f"{planted[1] / planted[0]:.4f}", f"{planted[2] / planted[0]:.4f}"]
        wanted += [f"{row['inward_gap']:.4f}" for row in scoring["mirror_pairs"]]
        wanted.append(f"{scoring['mirror_pairs'][0]['least_miss_of_any_law_of_the_exterior_records']:.4f}")
        wanted.append(f"{scoring['least_miss_of_an_affine_law_of_the_weighed_energy']:.4f}")
        couplings = scoring["coupling_needed_by_an_energy_law"]
        wanted += [f"−{-couplings['side_aligned']:.4f}", f"+{couplings['side_reversed']:.4f}"]
        self.assertEqual((couplings["birth"], couplings["mirror_aligned"]), (0, 0))
        wanted.append(f"{sum(scoring['release_profile']['read_second_over_first']['calibration_dwell']) / 2:.7f}")
        wanted.append(f"{scoring['controls']['half_load_step_at_calibration']:.4f}")
        self.assertEqual(scoring["controls"]["shutter_largest_difference_between_opening_words"], 0)
        released = self.transcripts["released"]["1"]["1/8"]["inward"]
        wanted += [f"{released[0][0][0]:.6f}", f"{self.transcripts['held']['1']['1/8']['inward'][0][0][0]:.6f}",
                   f"{2 * 2 * 12 / 25 * released[0][1][0]:.5f}"]
        self.assertAlmostEqual(abs(scoring["released_source_minus_held_source"]["1/8"]["birth_minus_mirror"]) * 1e8, 9, delta=0.5)
        self.assertAlmostEqual(2 * 2 * 12 / 25 * released[0][1][0] / step("held", 1, "1/8"), 0.018, places=3)
        wanted += [f"{draws['probability_allowance']:.6f}", f"{draws['widest_fraction_interval']:.3f}"]
        wanted += [f"{gap:.4f}" for gap in draws["mirror_pair_gaps"]]
        low, high = draws["second_over_first_release"]["calibration_dwell"]
        self.assertGreater(low, -0.0065)
        self.assertLess(high, 0.0194)
        wanted += ["−0.0065 to 0.0194", str(draws["seed"])]
        for alpha in ("-1/16", "1/16"):
            member = family["members"][alpha]
            wanted.append(f"{float(member['area_at_matched_volume_over_flat'][0]):.9f}")
            wanted.append(", ".join(f"{float(v):.5f}" for v in member["range_over_release_radius_at_central_clock"].values()))
            wanted.append(member["initial_inward_acceleration_at_radius"].replace("-", "−"))
        for row in scoring["cohorts"].values():
            wanted.append(" to ".join(f"{v:.10f}" for v in row["read_contact_fraction"]) if row["read_contact_fraction"][0] > 0.1
                          else "−2 × 10⁻¹⁰ to 2 × 10⁻¹⁰")
            if row["contact_population"] == "0":
                self.assertLessEqual(max(abs(v) for v in row["read_contact_fraction"]), 2e-10)
        wanted += ["`35/2`", "`35/8`", "`35/18`", "`19/2`", "`35/4`", "`581/192`", "`107/640`", "`581/8`", "`51/2`", "`17/2`", "`−33/2`",
                   "`0, 17/2, 0, 0`", "`51, 85/2, 26, 34`", "`51, 34, 26, 34`", "`86, 86, 53, 86`", "all 384 withheld outcomes",
                   "all 640 outcomes"]
        self.assertEqual(Q(self.replay["held_fourth_derivative_second_release"][1][1]) / 24, Q(581, 192))
        sixth = self.replay["held_sixth_derivative_third_release"]
        self.assertEqual((Q(sixth[1][1]) - Q(sixth[0][0])) / 720, Q(107, 640))
        self.assertEqual(self.replay["released_fourth_derivative_first_release"][0][:2], ["581/8", "153"])
        self.assertEqual(self.replay["placement_work"][str(self.source["guide"][0])], ["51/2", "17/2", "51/2", "51/2"])
        self.assertEqual(self.source["benches"]["released"]["electric_thirds_squared"], [14, 77])
        self.assertEqual(self.source["benches"]["held"]["electric_thirds_squared"], [23, 23])
        self.assertEqual((scoring["withheld_outcomes_inside_forecast"], draws["withheld_outcomes_inside_forecast"]), (384, 384))
        self.assertEqual(16 * (len(self.observations["records"]) + len(self.withheld["records"])), 640)
        for text in wanted:
            self.assertIn(text, page)


if __name__ == "__main__":
    unittest.main()
