"""Independent finite checks on the momentum and displacement readers."""

from collections import Counter
import json
from pathlib import Path
import unittest
import numpy as np

from . import meter, motion

HERE = Path(__file__).resolve().parent
MAIN = json.loads((HERE / "readings.json").read_text())
CHECK = json.loads((HERE / "checks.json").read_text())


class TestPacket(unittest.TestCase):
    def test_two_position_pointer(self):
        # Complete pair detector with two field basis vectors realizing
        # each vacuum overlap. The port reads the vacancy on the left.
        U = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
        for entry in MAIN["trials"]:
            costs = MAIN["pulse_meter"]["calibrated_costs"]
            if entry != MAIN["trials"][0]:
                costs = costs[::-1]
            for arm in entry["preparations"]:
                meter0 = arm["uniform_vacuum"]
                sign = arm["charge"]
                for sense, label in ((1, "positive"), (-1, "negative")):
                    expected = meter0["vacancy_left_" + label + "_kick"]
                    for k, cost in enumerate(costs):
                        total = 0
                        for charge, n in ((1, 6), (0, 1 + sign), (-3, 2 - sign)):
                            f = np.exp(-(charge**2) * cost / 72)
                            start = np.array(
                                [[np.exp(1j * sense * np.pi / 6), 0], [f, np.sqrt(1 - f * f)]]
                            ) / np.sqrt(10)
                            total += n * np.linalg.norm((U @ start)[0]) ** 2 / 9
                        self.assertAlmostEqual(expected[k], total, places=10)

    def test_commutator_with_distinct_stocks(self):
        # Full words, no permutation algebra, no cancellation shortcuts.
        def H(state):
            out = Counter()
            for x, z in state.items():
                out[x] += (9 + 16 * sum((i == 0) != (j == 0) for i, j in zip(x, x[1:]))) * z
                for i in range(9):
                    a = list(x)
                    a[i], a[i + 1] = a[i + 1], a[i]
                    out[tuple(a)] -= z
            return out

        def X(state):
            return Counter({x: sum(i for i, v in enumerate(x) if v) * z for x, z in state.items()})

        _, third = motion.commutators()
        for h in range(10):
            x = list(range(1, 10))
            x.insert(h, 0)
            start = Counter({tuple(x): 1})
            result = Counter()
            for coeff, funcs in (
                (1, [X, H, H, H]),
                (-3, [H, X, H, H]),
                (3, [H, H, X, H]),
                (-1, [H, H, H, X]),
            ):
                v = start
                for f in funcs:
                    v = f(v)
                result.update({y: coeff * z for y, z in v.items()})
            ref = {tuple(x[j] for j in p): z for p, z in third[h].items()}
            self.assertEqual({y: z for y, z in result.items() if z}, ref)

    def test_integrity_of_coherence_control(self):
        for trial in CHECK["motion"]:
            for arm in trial["neutral_positive"]:
                for record in arm.values():
                    self.assertGreater(record["unfiltered_minimum_rank_shift"], 0)
                    self.assertGreater(record["min_group_score_at_readout"], 7)
                    self.assertGreater(
                        min(record["coherent_minus_marked_displacement_leading"]),
                        100 * record["difference_error_upper"],
                    )
            x, y = [a["actual_herald"] for a in trial["neutral_positive"]]
            margin = np.array(y["conditioned_reference"]) - x["conditioned_reference"]
            self.assertGreater(
                min(margin) * meter.EXPOSURE, 2 * x["preparation_return_displacement_error"]
            )

    def test_alternate_assignment_control(self):
        # One vacancy distinguishes all positions even when the stocks
        # cannot be individually resolved. Calibration off and a scalar
        # density control must remove the observed kick distinction.
        for h in range(10):
            self.assertAlmostEqual(sum(i for i in range(10) if i != h) / 9, meter.CENTRE[h])
        for a in MAIN["trials"]:
            n, p = a["preparations"]
            self.assertEqual(n["untreated"]["initial_speed"], p["untreated"]["initial_speed"])
            self.assertLess(n["uniform_vacuum"]["speed_slope"], p["uniform_vacuum"]["speed_slope"])
            self.assertGreater(n["reversed_weak_overlap"], p["reversed_weak_overlap"])
            charges = n["uniform_vacuum"]["profile"]["initial"]
            self.assertLess(max(map(abs, charges)), 1e-12)
            self.assertGreater(n["actual_herald"]["profile"]["initial"][1], 0)
            self.assertGreater(n["actual_herald"]["profile"]["current_weighted"][1], 0)

    def test_shell_reader_accepts_planted_spectra(self):
        control = meter.shell([np.sqrt(4 + i * i) - 2 for i in (1, 2, 3)])
        self.assertAlmostEqual(control["inferred_rest"], 2, places=12)
        self.assertAlmostEqual(control["relative_miss"], 0, places=12)
        for t in MAIN["trials"]:
            for row in t["preparations"]:
                x = row["actual_herald"]["common_shell"]
                self.assertGreater(x["relative_miss"], 0.00039)
                self.assertLess(x["relative_miss"], 0.00040)

    def test_path_controls(self):
        g = CHECK["geometry"]
        self.assertEqual(g["paths"], 1208)
        self.assertEqual(g["actual_ratio_minus_one"]["negative"], 33)
        self.assertEqual(g["initial_neutral_through_one"]["negative"], 517)
        self.assertEqual(g["uniform_ratio_minus_one"]["positive"], 1208)
        self.assertEqual(g["simultaneous"], 676)


if __name__ == "__main__":
    unittest.main()
