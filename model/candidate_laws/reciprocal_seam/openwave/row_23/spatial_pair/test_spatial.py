"""Reconstruct the predictions, then break each independent measurement."""

from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
import json
import subprocess
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # sibling modules are imported by bare name
import calibrated  # noqa: E402
import elastic  # noqa: E402
import spatial  # noqa: E402


class Comparisons(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data, cls.prior = spatial.read()
        cls.returns = json.loads((spatial.HERE / "elastic.json").read_text())

    def test_standalone_reader_ignores_another_measure(self):
        subprocess.run(
            [
                sys.executable, "-B", "-c",
                "import sys, types; sys.modules['measure'] = types.ModuleType('measure'); "
                "import acquire; assert acquire.measure.HERE == acquire.PAIR; "
                "assert sys.modules['measure'] is not acquire.measure",
            ],
            cwd=spatial.HERE,
            check=True,
        )

    def test_held_response(self):
        with redirect_stdout(StringIO()):
            banks, worst = spatial.run(self.data, self.prior)
            held, gap, error = elastic.check(self.data, self.prior, self.returns)
        self.assertEqual(len(banks), 2)
        self.assertGreater(gap, 0.29)
        self.assertLess(max(held, error), 4e-12)
        self.assertLess(worst["inferred_profile"], 1e-10)

    def test_phase_independent_calibration(self):
        with redirect_stdout(StringIO()):
            calibrated.check(self.data, self.returns)

    def test_wrong_amount_of_work(self):
        d = deepcopy(self.returns)
        for det in d["trials"][2]["coherent"]["work_by_band"]:
            for channel in det:
                channel[-1] = round(channel[-1] * 0.98)
        with redirect_stdout(StringIO()), self.assertRaises(AssertionError):
            calibrated.check(self.data, d)

    def test_absent_one_probe_response(self):
        d = deepcopy(self.data)
        trials = d["banks"][1]["targets"][1]
        trials["untagged"]["outside"][0] = trials["sharp"][0]["outside"][0]
        with redirect_stdout(StringIO()), self.assertRaises(AssertionError):
            spatial.run(d, self.prior)

    def test_sharp_charge_at_ordinary_vacancy(self):
        d = deepcopy(self.data)
        trials = d["banks"][0]["targets"][2]
        trials["untagged"]["signed"] = trials["sharp"][1]["signed"]
        with redirect_stdout(StringIO()), self.assertRaises(AssertionError):
            spatial.run(d, self.prior)

    def test_unseen_marker(self):
        d = deepcopy(self.returns)
        for r in d["trials"]:
            r["coherent"] = r["marked"]
        with redirect_stdout(StringIO()), self.assertRaises(AssertionError):
            elastic.check(self.data, self.prior, d)

    def test_swap_held_exterior_interventions(self):
        d = deepcopy(self.returns)
        a, b = d["trials"][:4:3]
        a["coherent"], b["coherent"] = b["coherent"], a["coherent"]
        with redirect_stdout(StringIO()), self.assertRaises(AssertionError):
            elastic.check(self.data, self.prior, d)

    def test_exchange_blank_and_leakage(self):
        d = deepcopy(self.returns)
        readings = d["trials"][-1]["coherent"]["work_by_band"][0]
        readings[0][3] -= 1000000
        readings[1][3] += 500000
        readings[2][3] += 500000
        with redirect_stdout(StringIO()), self.assertRaises(AssertionError):
            elastic.check(self.data, self.prior, d)


if __name__ == "__main__":
    unittest.main()
