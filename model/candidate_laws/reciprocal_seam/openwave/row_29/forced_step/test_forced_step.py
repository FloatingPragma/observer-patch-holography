"""Controls of the forced face step: dimensions, the three requirements and the changed laws."""

from fractions import Fraction
import random
import unittest

from sympy import Matrix
from sympy.polys.domains import ZZ
from sympy.polys.matrices import DomainMatrix

from model.candidate_laws.reciprocal_seam.electric import ElectricField
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_27.source_written_clock import source_map
from model.candidate_laws.reciprocal_seam.openwave.row_29.forced_step import forced_step as study

REGISTERED = f"level1-seed{study.SEED}"


def run(chart, law, field, ticks):
    electric, magnetic, history = list(field), [Fraction(0)] * chart.faces, [(list(field), None)]
    for _ in range(ticks):
        electric, magnetic = study.advance(law, electric, magnetic)
        history.append((electric, magnetic))
    return history


def dense_rank(unknowns, rows):
    matrix = [[row.get(k, 0) for k in range(unknowns)] for row in rows]
    return DomainMatrix(matrix, (len(rows), unknowns), ZZ).rank()


class ForcedStepTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.record = study.result()
        cls.charts = {chart["chart"]: chart for chart in cls.record["charts"]}
        cls.controls = {control["chart"]: control for control in cls.record["controls"]}
        graph, reverse, enrolled = study.archive(1)
        cls.level1 = study.sphere_chart(REGISTERED, "declared chart, registered seed", graph, reverse, enrolled)
        cls.island = study.sphere_chart("level1-island", "island", graph, reverse,
                                        study.island_enrollment(graph, reverse))
        cls.camera, cls.camera_faces, cls.launch = study.camera_chart()

    def test_the_record_is_the_file(self):
        self.assertTrue(matches(study.OUT, self.record))
        self.assertEqual(len(self.charts), 8 + 16 + 1 + 2)

    def test_dimensions_equal_the_number_of_faces_where_every_face_has_one_cycle(self):
        for name, chart in self.charts.items():
            kinds = chart["faces_by_boundary"]
            one_cycle = kinds["one_simple_cycle"] + kinds["one_cycle_with_bridges"]
            for requirement in ("gauss_and_locality", "rest_and_locality"):
                space = chart[requirement]
                self.assertEqual(space["dimension"], space["unknowns"] - space["rank"], name)
                self.assertEqual(space["dimension"], chart["boundary_cycles"], name)
            if name in ("level1-island", "figure-eight"):
                self.assertEqual(chart["dimension_minus_faces"], 1, name)
                self.assertEqual(kinds["several_cycles"], 1, name)
            else:
                self.assertEqual(one_cycle, chart["faces"], name)
                self.assertEqual(chart["gauss_and_locality"]["dimension"], chart["faces"], name)
                self.assertEqual(chart["rest_and_locality"]["dimension"], chart["faces"], name)
                self.assertEqual(chart["faces_with_another_dimension"], [], name)
            self.assertEqual(chart["bridge_entries_forced_to_zero"], chart["bridges"], name)
            self.assertEqual(chart["registered_step_failures"], {"G": 0, "L": 0, "S": 0}, name)
            self.assertEqual(chart["nonzero_entries_of_D_C"], 0, name)

    def test_the_elimination_agrees_with_a_dense_rank(self):
        for chart in (self.level1, self.island, study.figure_eight()):
            for requirement in "GS":
                unknowns, rows = study.equations(chart, requirement)
                self.assertEqual(study.exact_rank(rows), dense_rank(unknowns, rows), (chart.name, requirement))
        self.assertEqual(study.exact_rank([{0: 2, 1: 4}, {0: 3, 1: 6}, {1: 5, 2: 1}, {0: 1, 2: 7}]), 3)

    def test_every_solution_on_a_one_cycle_face_is_a_multiple_of_its_curl_column(self):
        chart = self.level1
        for f in range(chart.faces):
            seams = chart.boundary[f]
            owners = sorted({owner for i in seams for owner in chart.seams[i]})
            gauss = Matrix(len(owners), len(seams), lambda r, c: (owners[r] == chart.seams[seams[c]][0])
                           - (owners[r] == chart.seams[seams[c]][1]))
            basis = gauss.nullspace()
            self.assertEqual(len(basis), 1, f)
            column = Matrix([chart.curl[f].get(i, 0) for i in seams])
            self.assertEqual(Matrix.hstack(basis[0], column).rank(), 1, f)
            self.assertEqual(sum(1 for i in seams if chart.bridge(i)), sum(1 for i in seams if i not in chart.curl[f]))

    def test_the_registered_step_keeps_gauss_locality_and_resting_charges(self):
        rng = random.Random(29)
        for chart in (self.level1, self.camera):
            law = study.face_step(chart)
            self.assertEqual(study.failures(chart, law), {"G": 0, "L": 0, "S": 0})
            self.assertTrue(study.a_multiple_of_the_curl(chart, law))
            # (S) as a reading: a potential field with zero face readings does not move.
            rest = chart.gradient({owner: Fraction(rng.randint(-9, 9), rng.randint(1, 5)) for owner in chart.owners})
            for electric, magnetic in run(chart, law, rest, 4)[1:]:
                self.assertEqual(electric, rest)
                self.assertFalse(any(magnetic))
            # (G) as a reading: every owner's outward sum is kept from an arbitrary state.
            state = [Fraction(rng.randint(-9, 9), rng.randint(1, 5)) for _ in chart.seams]
            for electric, _ in run(chart, law, state, 4)[1:]:
                self.assertEqual(chart.divergence(electric), chart.divergence(state))

    def test_each_changed_law_breaks_exactly_its_requirement(self):
        rng = random.Random(2929)
        for chart in (self.level1, self.camera):
            rest = chart.gradient({owner: Fraction(rng.randint(-9, 9)) for owner in chart.owners})
            state = [Fraction(rng.randint(-9, 9)) for _ in chart.seams]
            for name, law in study.laws(chart).items():
                broken = {key for key, count in study.failures(chart, law).items() if count}
                self.assertEqual(broken, set(study.BREAKS[name]), (chart.name, name))
                moved = run(chart, law, rest, 1)[1][0] != rest
                leaked = chart.divergence(run(chart, law, state, 1)[1][0]) != chart.divergence(state)
                self.assertEqual(moved, "S" in broken, (chart.name, name))
                self.assertEqual(leaked, "G" in broken, (chart.name, name))
                self.assertEqual(study.a_multiple_of_the_curl(chart, law), name in ("registered", "other_time_unit"))

    def test_a_planted_sign_error_is_detected(self):
        chart = self.level1
        n, m = study.face_step(chart)
        seam = next(iter(m[0]))
        flipped = [dict(column) for column in m]
        flipped[0][seam] = -flipped[0][seam]
        self.assertEqual({k for k, v in study.failures(chart, (n, flipped)).items() if v}, {"G"})
        moved = [dict(row) for row in n]
        moved[0][seam] = -moved[0][seam]
        self.assertEqual({k for k, v in study.failures(chart, (moved, m)).items() if v}, {"S"})
        outside = next(i for i in range(len(chart.seams)) if i not in chart.boundary[0])
        wider = [dict(column) for column in m]
        wider[0][outside] = Fraction(1)
        self.assertGreater(study.failures(chart, (n, wider))["L"], 0)

    def test_the_step_is_the_step_of_the_repository(self):
        # The camera against electric.ElectricField, every seam and face through six steps.
        chart, law = self.camera, study.face_step(self.camera)
        field = chart.circuit({self.launch: 3})
        registered = ElectricField(chart.seams, dict(zip(chart.seams, field)), faces=self.camera_faces)
        for electric, magnetic in run(chart, law, field, 6)[1:]:
            registered.step(study.STEP)
            self.assertTrue(all(registered.read(a, b) == electric[i] for i, (a, b) in enumerate(chart.seams)))
            self.assertTrue(all(registered._magnetic[face] == magnetic[f]
                                for f, face in enumerate(self.camera_faces)))
        # The declared chart of the Level 2 sphere against declared_steps of row 27.
        graph, reverse, enrolled = study.archive(2)
        chart = study.sphere_chart("level2", "declared chart, registered seed", graph, reverse, enrolled)
        changes = [(1, 66, 3), (64, 67, -2)]
        field = [Fraction(0)] * len(chart.seams)
        for a, b, value in changes:
            field[chart.index[min(a, b), max(a, b)]] = Fraction(value if a < b else -value)
        mine = [str(chart.reading(electric, 1, 66)) for electric, _ in run(chart, study.face_step(chart), field, 8)]
        self.assertEqual(mine, source_map.declared_steps(source_map.Sphere(), changes))

    def test_two_weights_on_a_face_with_two_cycles(self):
        for entry in self.record["lobe_freedom"]:
            self.assertEqual(entry["failures"], {"G": 0, "L": 0, "S": 0})
            self.assertFalse(entry["a_multiple_of_the_curl"])
            self.assertEqual(len(entry["cycles"]), 2)
        island = self.charts["level1-island"]
        self.assertEqual((island["bridges"], island["faces_with_another_dimension"][0]["cycles"]), (1, [16, 6]))
        self.assertEqual(self.charts["figure-eight"]["faces_with_another_dimension"][0]["bridges"], 0)

    def test_second_difference_and_conserved_form_for_any_face_weights(self):
        rng = random.Random(292929)
        chart = self.level1
        write = [Fraction(rng.randint(1, 9), 20) for _ in range(chart.faces)]       # lambda_f
        read = [Fraction(rng.randint(1, 9), 20) for _ in range(chart.faces)]        # nu_f
        law = ([{i: nu * c for i, c in column.items()} for nu, column in zip(read, chart.curl)],
               [{i: lam * c for i, c in column.items()} for lam, column in zip(write, chart.curl)])
        self.assertEqual(study.failures(chart, law), {"G": 0, "L": 0, "S": 0})
        state = [Fraction(rng.randint(-9, 9), rng.randint(1, 5)) for _ in chart.seams]
        history = run(chart, law, state, 5)

        def circulation(electric):
            return [sum(c * electric[i] for i, c in column.items()) for column in chart.curl]

        def form(electric, magnetic):
            return (sum(x * x for x in electric) + sum(lam / nu * b * b for lam, nu, b in zip(write, read, magnetic))
                    - sum(lam * b * around for lam, b, around in zip(write, magnetic, circulation(electric))))

        for (before, _), (present, _), (after, _) in zip(history, history[1:], history[2:]):
            kicked = chart.circuit({f: lam * nu * around
                                    for f, (lam, nu, around) in enumerate(zip(write, read, circulation(present)))})
            self.assertEqual([a - 2 * p + b for a, p, b in zip(after, present, before)], [-x for x in kicked])
        zero = [Fraction(0)] * chart.faces
        self.assertEqual({form(electric, magnetic or zero) for electric, magnetic in history}, {form(state, zero)})
        # The registered step is the member with K_f = h^2 / A_f.
        registered = study.face_step(chart)
        for f, area in enumerate(chart.areas):
            i, sign = next(iter(chart.curl[f].items()))
            self.assertEqual(registered[0][f][i] * registered[1][f][i], study.STEP ** 2 / area * sign * sign)

    def test_the_receivers_separate_the_changed_laws(self):
        camera = self.controls["level202-camera"]
        self.assertEqual([receiver["face"] for receiver in camera["receivers"]], [19, 30, 86])
        rest, circuits = camera["preparations"]["rest"]["laws"], camera["preparations"]["receiver_circuits"]["laws"]
        quiet = [0] * study.TICKS
        self.assertEqual(rest["registered"]["faces_with_a_nonzero_reading_by_tick"], quiet)
        self.assertEqual(rest["registered"]["seams_changed_since_release_by_tick"], quiet)
        unsigned = rest["unsigned_face_read"]["receivers"]
        self.assertEqual([r["first_tick_the_reading_differs_from_the_registered_step"] for r in unsigned], [1, 1, 1])
        self.assertEqual([(r["reading"], r["registered_reading"]) for r in unsigned],
                         [("-7/9", "-1"), ("11/9", "1"), ("-11/9", "-1")])
        weighted = rest["weighted_face_read"]["receivers"]
        self.assertEqual([r["first_tick_the_reading_differs_from_the_registered_step"] for r in weighted], [9, 1, 1])
        for name in ("registered", "unsigned_face_read", "weighted_face_read", "wider_seam_write", "other_time_unit"):
            for preparation in camera["preparations"].values():
                self.assertEqual(preparation["laws"][name]["owners_with_a_changed_gauss_comparison_by_tick"], quiet)
        leak = circuits["unsigned_seam_write"]
        self.assertEqual(leak["owners_with_a_changed_gauss_comparison_by_tick"][0], 31)
        self.assertEqual([r["first_tick_a_gauss_comparison_changes"] for r in leak["receivers"]], [1, 1, 1])
        self.assertEqual([[value for _, value in r["gauss_comparisons"]] for r in leak["receivers"]],
                         [["-4", "4"], ["0", "-10/3"], ["10/3", "2/3"]])
        birth = camera["preparations"]["birth_circuit"]["laws"]["unsigned_seam_write"]
        self.assertEqual(birth["owners_with_a_changed_gauss_comparison_by_tick"][0], 10)
        self.assertEqual([r["first_tick_a_gauss_comparison_changes"] for r in birth["receivers"]], [14, 7, 11])
        # A law that keeps all three requirements with another time unit is read apart as well.
        other = circuits["other_time_unit"]["receivers"]
        self.assertEqual([(r["reading"], r["registered_reading"]) for r in other], [("15/8", "1")] * 3)
        sphere = self.controls[REGISTERED]["preparations"]
        self.assertEqual(sphere["rest"]["laws"]["registered"]["faces_with_a_nonzero_reading_by_tick"], quiet)
        self.assertEqual(sphere["rest"]["laws"]["unsigned_face_read"]["faces_with_a_nonzero_reading_by_tick"][0], 27)
        self.assertEqual(sphere["birth_circuit"]["laws"]["unsigned_seam_write"]
                         ["owners_with_a_changed_gauss_comparison_by_tick"][0], 18)
        self.assertEqual(sphere["birth_circuit"]["laws"]["registered"]
                         ["owners_with_a_changed_gauss_comparison_by_tick"], quiet)


if __name__ == "__main__":
    unittest.main()
