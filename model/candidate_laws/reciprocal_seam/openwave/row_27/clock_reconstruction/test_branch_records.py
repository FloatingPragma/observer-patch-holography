"""Verify that the retained clock readings use their own admitted outcome branches."""

import json
import unittest
from copy import deepcopy

from .check_circuit import HERE, check_projection


class ClockBranchTests(unittest.TestCase):
    def setUp(self):
        self.panels = json.loads((HERE / "fresh-branches.json").read_bytes())["cohorts"]
        rows = json.loads((HERE / "observations.json").read_bytes())["cohorts"]
        self.observations = {row["id"]: row for row in rows}

    def test_retained_readings_agree_with_all_fresh_branches(self):
        self.assertEqual(len(self.panels), 22)
        for panel in self.panels:
            check_projection(panel, self.observations[panel["id"]], 2e-10)

    def test_invalid_fresh_laws_and_changed_reading(self):
        original = self.panels[0]
        observation = self.observations[original["id"]]
        for field, index, value in (("flux", 1, float("nan")), ("phase_y", 2, False),
                                    ("phase", 2, 1e-14), ("flux", 0, -1e-14),
                                    ("phase_y", 1, 0.125)):
            with self.subTest(field=field, outcome=index, weight=value):
                mutated = deepcopy(original)
                mutated["final"][field][index] = value
                with self.assertRaises(ValueError):
                    check_projection(mutated, observation, 2e-10)
        for value in (True, 0.125):
            mutated = deepcopy(observation)
            mutated["initial"]["flux"] = value
            with self.assertRaises(ValueError):
                check_projection(original, mutated, 2e-10)
