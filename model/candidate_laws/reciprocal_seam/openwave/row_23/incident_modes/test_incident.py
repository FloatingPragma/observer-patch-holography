from contextlib import redirect_stdout
from io import StringIO
import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # sibling modules are imported by bare name
import incident  # noqa: E402


class TestProbe(unittest.TestCase):
    def setUp(self):
        self.record = json.loads(incident.OUTPUT.read_text())
        self.high = self.record["targets"][2]["modes"][-1]

    def check(self):
        with redirect_stdout(StringIO()):
            incident.read(self.record)

    def test_held(self):
        self.check()

    def test_incident_meter(self):
        self.high[0] *= 2
        with self.assertRaises(AssertionError):
            self.check()

    def test_action(self):
        self.high[1][1] += 1000000
        with self.assertRaises(AssertionError):
            self.check()

    def test_quantum_gain(self):
        self.high[4] = self.record["targets"][2]["blank"]
        with self.assertRaises(AssertionError):
            self.check()

    def test_missing_remote_response(self):
        site = self.record["targets"][-1]
        site["remote"][-1][1] = site["blank"]
        with self.assertRaises(AssertionError):
            self.check()
