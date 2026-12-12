"""Independent receiver table and mutations for the five-site comparison."""

from fractions import Fraction as F
import importlib.util
from pathlib import Path
import unittest


spec = importlib.util.spec_from_file_location("identity_check", Path(__file__).with_name("check.py"))
study = importlib.util.module_from_spec(spec)
spec.loader.exec_module(study)


class TestIdentity(unittest.TestCase):
    def test_terminal_table(self):
        result = study.run()
        rows = result["primary"]["joint_with_first_bit"]
        for position in (0, 2):
            for tag in "UL":
                trials = rows[f"{position}{tag}"]
                self.assertEqual(len(trials), 2)
                for index, outcome in enumerate(trials):
                    self.assertEqual(F(outcome["p"]), F(1, 2))
                    self.assertEqual(outcome["first_strict"], position // 2)
                    self.assertEqual(outcome["local_record"], (
                        (1, 2, 0, 0), (2, 0, 1, 3*index, -3*index),
                        ((1, -3*(1-index)), (1, -3*index))))
        self.assertTrue(all(x["local_record"][2][1] == (0, 0) for x in rows["sham"]))

    def test_unique_controls(self):
        rules = study.run()["alternative_rules"]
        clean = [r["rule_01_12_02"] for r in rules if r["detects"] and r["rejects_sham"]]
        carries = [r["rule_01_12_02"] for r in rules if r["reads_tags"]]
        self.assertEqual(clean, [("keep", "keep", "strict")])
        self.assertEqual(carries, [("swap", "swap", "strict")])
        self.assertEqual(next(r["p_single"]["sham"] for r in rules if r["reads_tags"]), "1")

    def test_changed_rule_cannot_pass_for_native(self):
        families = {"sham": (0, 6, 0, 6, 0)}
        for i in (0, 2, 4):
            for name, tag in (("U", 4), ("L", 5)):
                word = list(families["sham"])
                word[i] = tag
                families[f"{i}{name}"] = tuple(word)
        with self.assertRaisesRegex(ValueError, "tag control"):
            study.all_tests(study.compare(families, study.MIXED), False)
        # A receiver that can peek at the launcher's gauge-independent strict flag.
        leaked = study.compare(families)
        for records in leaked.values():
            records["joint"] = records["extra"]
        with self.assertRaisesRegex(ValueError, "downstream separation"):
            study.all_tests(leaked, False)


if __name__ == "__main__":
    unittest.main()
