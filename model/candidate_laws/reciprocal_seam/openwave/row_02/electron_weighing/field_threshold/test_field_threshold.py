"""Independent field recurrence and charge-custody checks on the two endpoint readings."""

from fractions import Fraction
from itertools import pairwise
import json
from pathlib import Path
import unittest


HERE = Path(__file__).resolve().parent
WIRING = HERE.parents[2] / "row_30/collective-wiring.json"


def impulse_at_birth(wiring):
    """Eliminate the face magnetic records and evolve only the signed seam readings."""
    edges = [(e["a"], e["b"]) for e in wiring["edges"]]
    incidence = []
    for rim in wiring["faces"]:
        directed = set(pairwise([*rim, rim[0]]))
        incidence.append([int((a, b) in directed) - int((b, a) in directed) for a, b in edges])
    birth = wiring["source"]
    observed = edges.index((birth["a"], birth["b"]))
    previous = current = list(map(Fraction, incidence[-1]))
    readings = [current[observed]]
    for _ in range(5):
        loops = [sum(a*b for a, b in zip(current, column)) for column in incidence]
        repeated = [sum(n*row[j] for n, row in zip(loops, incidence)) for j in range(len(edges))]
        following = [2*e - old - curl/9 for e, old, curl in zip(current, previous, repeated)]
        previous, current = current, following
        readings.append(current[observed])
    return readings


class FieldThresholdTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads((HERE / "readings.json").read_bytes())
        cls.wiring = json.loads(WIRING.read_bytes())

    def test_pulse_reaches_the_same_receivers(self):
        birth = self.wiring["source"]
        self.assertEqual(self.data["birth_offsets"], [birth["a"], birth["b"]])
        self.assertEqual(self.data["driven_face"], self.wiring["faces"][2])
        self.assertTrue(set(self.data["birth_offsets"]).isdisjoint(self.data["driven_face"]))
        impulse = impulse_at_birth(self.wiring)
        self.assertEqual(impulse[:3], [0, 0, Fraction(-1, 81)])
        self.assertEqual(impulse[-1], Fraction(-43, 19683))
        self.assertEqual([p["added_flux_per_seam_thirds"] for p in self.data["panels"]], [-10000, 0, 10000])
        baseline = self.data["panels"][1]
        self.assertEqual(len(self.data["driven_face"]), 6)
        self.assertEqual([baseline[name]["initial_driven_face_circulation_thirds"]
                          for name in ("empty", "supplied_double", "repair_withheld")],
                         ["0", "-9", "-9"])
        for panel in self.data["panels"]:
            per_seam = panel["added_flux_per_seam_thirds"]
            for name in ("empty", "supplied_double", "repair_withheld"):
                circulation = Fraction(panel[name]["initial_driven_face_circulation_thirds"])
                silent = Fraction(baseline[name]["initial_driven_face_circulation_thirds"])
                self.assertEqual(circulation - silent, len(self.data["driven_face"]) * per_seam)
                path = list(map(Fraction, panel[name]["home_outward_thirds_by_field_mark"]))
                reference = list(map(Fraction, baseline[name]["home_outward_thirds_by_field_mark"]))
                self.assertEqual(path, [base + per_seam*gain for base, gain in zip(reference, impulse)])
            self.assertEqual(panel["supplied_double"]["before"], panel["repair_withheld"]["before"])
            self.assertEqual([Fraction(v) for v in panel["empty"]["before"]["charges_thirds"]], [0, 0])

    def test_joint_sharp_load_and_charge_resolve_the_daughter(self):
        for panel in self.data["panels"]:
            for name, initial, expected in (("empty", [0, 0], [([0, 0], 2, 0)]),
                                           ("repair_withheld", [0, 2], [([0, 2], 2, 0)]),
                                           ("supplied_double", [0, 2], [([1, 1], 1, 0), ([1, 1], -1, -3)]*2)):
                with self.subTest(pulse=panel["added_flux_per_seam_thirds"], preparation=name):
                    trial = panel[name]
                    self.assertEqual(trial["before"]["sharp_loads"], initial)
                    self.assertEqual([int(q) for q in trial["before"]["charges_thirds"]],
                                     [0, -3] if name != "empty" else [0, 0])
                    before = Fraction(trial["before"]["outward_thirds"])
                    self.assertEqual(Fraction(trial["before"]["peer_outward_thirds"]), -before)
                    self.assertEqual(len(expected), len(trial["outcomes"]))
                    home = either = probability = Fraction(0)
                    for i, (row, (loads, amplitude, transfer)) in enumerate(zip(trial["outcomes"], expected)):
                        after = row["after"]
                        self.assertEqual((after["sharp_loads"], row["amplitude_halves"], row["transfer_thirds"]),
                                         (loads, amplitude, transfer))
                        self.assertEqual((row["coin"], row["collar"]), (i // 2, -2) if name == "supplied_double"
                                         else (None, None))
                        self.assertEqual(Fraction(after["outward_thirds"]), before + transfer)
                        self.assertEqual(Fraction(after["peer_outward_thirds"]), -(before + transfer))
                        charges = list(map(int, after["charges_thirds"]))
                        self.assertEqual(charges, [transfer, sum(map(int, trial["before"]["charges_thirds"]))-transfer])
                        identified = [q == -3 and load == 1 for load, q in zip(loads, charges)]
                        weight = Fraction(amplitude**2, 4)
                        probability += weight
                        home += identified[0]*weight
                        either += any(identified)*weight
                    self.assertEqual((probability, home, either), (1, Fraction(1, 2), 1)
                                     if name == "supplied_double" else (1, 0, 0))
                    self.assertEqual((trial["lower_at_home"], trial["lower_at_either_endpoint"]), (home, either))

    def test_all_sharp_material_columns(self):
        self.assertEqual(self.data["nonzero_native_terms"], {"repair": 55, "exchange": 49, "withhold": 49})


if __name__ == "__main__":
    unittest.main()
