"""Small checks on the published terminal tuples. No archive mount needed."""

from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import unittest

HERE = Path(__file__).resolve().parent
spec = spec_from_file_location("row02_terminal", HERE / "terminal.py")
terminal = module_from_spec(spec)
spec.loader.exec_module(terminal)


class TerminalTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.receipt = json.loads((HERE / "terminal.json").read_text())
        cls.pairs = terminal.pulse_groups()

    def test_every_word(self):
        self.assertEqual([terminal.decode(i) for i in range(4)], [(1, 0), (1, 1), (0, 0), (0, 1)])
        with self.assertRaises(ValueError):
            terminal.decode(255)

    def test_all_terminal_counts(self):
        events = []
        for line in self.receipt["observations"]:
            row, load, chart, trial, raw, corrected = map(int, line.split(","))
            events.append(
                dict(component=row, source_load=load, chart=chart, trial=trial, joint=[raw, corrected])
            )
        groups = terminal.classify(events, self.pairs)
        self.assertEqual({k: terminal.summarize(v) for k, v in groups.items()}, self.receipt["summary"])
        self.assertEqual(len({e["component"] for e in events}), 374)
        self.assertEqual(len(groups["antipodal"]), 34)
        self.assertEqual(sum(e["joint"][1] in (0, 3) for e in groups["other"]), 28)

    def test_lead_and_reversed_orientation(self):
        rows = self.receipt["trial_75"]
        self.assertEqual(self.pairs[75], [4, 7])
        self.assertEqual({e["chart"] for e in rows}, {30})
        lower = [e for e in rows if e["joint"][1] == 2]
        self.assertEqual(sorted(e["source_load"] for e in lower), [0, 0, 2, 2])
        self.assertEqual(
            sorted(e["corrected_inferred_birth_change_thirds"] for e in lower), [-3, -3, 0, 0]
        )
        lead = next(e for e in rows if e["component"] == 79044661257994)
        self.assertEqual(lead["rows"], [48693617, 48693641, 48693620])
        self.assertEqual(lead["joint"], [2, 2])
        for e in rows:
            self.assertEqual(
                terminal.inferred_birth_change(e["source_load"], e["joint"][1]),
                e["corrected_inferred_birth_change_thirds"],
            )
            terminal.copies(*e["joint"], (2, e["held"]), e["receiver"])
            with self.assertRaisesRegex(ValueError, "Held copy"):
                terminal.copies(*e["joint"], (2, e["held"] ^ 2), e["receiver"])
            with self.assertRaisesRegex(ValueError, "Receiver copy"):
                terminal.copies(*e["joint"], (2, e["held"]), e["receiver"] ^ 1)

    def test_sensitivity_separate_from_integrity(self):
        # Exchanging both Z levels on the return changes the active sign.
        # The three copies agree even when the physical prediction fails.
        terminal.copies(2, 3, (2, 3), 17)
        flipped = dict(component="control", trial=75, joint=[2, 3])
        with self.assertRaisesRegex(ValueError, "scalar return"):
            terminal.classify([flipped], self.pairs)
        with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
            terminal.checked(b"changed record", terminal.DISCOVERY)


if __name__ == "__main__":
    unittest.main()
