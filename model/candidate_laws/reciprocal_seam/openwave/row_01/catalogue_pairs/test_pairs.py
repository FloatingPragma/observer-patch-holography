"""Run with python3 -B -m unittest discover -s <this directory>."""

from collections import Counter
import json
import unittest

if __package__:
    from . import measure as m
else:
    import measure as m


class TestPairs(unittest.TestCase):
    def test_replay_and_held(self):
        record = m.measure(m.inputs())
        self.assertEqual(record, json.loads((m.HERE / "receipt.json").read_text()))
        self.assertEqual((record["scanned"], record["selected"]), (1189, 21))
        self.assertEqual(record["calibration"], [2493645, 2493646])
        self.assertEqual(record["held_scores"], {"-3": 3, "0": 14, "3": 3})
        self.assertEqual(record["held_individual"], 40)
        held = [r for r in record["records"] if r[:2] != record["calibration"]]
        self.assertEqual(set(tuple(r[6:8]) for r in held), {(4, 4), (4, 5), (5, 4), (5, 5)})
        self.assertEqual(Counter(r[11] for r in held), {-3: 3, 0: 14, 3: 3})

    def test_geometry_and_material_selection(self):
        rows = m.inputs()
        expected = m.select(rows)
        for row in rows:
            row[6] = row[7] = None
            for edge in row[8]:
                edge[6] = None
        self.assertEqual(m.select(rows[::-1]), expected)

    def test_changed_readers(self):
        controls = m.measure(m.inputs())["control_mismatches_all"]
        for name in ("equal", "half_gap", "reverse"):
            self.assertEqual(controls[name]["scores"], 7)
        self.assertEqual(
            controls["common_shift"], dict(shares=["3/2", "-3/2"], scores=0, individual=42, sums=21)
        )

    def test_changed_held_terms(self):
        for count, failure in ((1, "gap prediction"), (2, "individual prediction")):
            rows = m.inputs()
            k = (4815773, 4815774)
            row = next(r for r in rows if tuple(r[:2]) == k)
            for i in m.select(rows)[k][:count]:
                edge = row[8][i]
                edge[6] += 1 - m.load(edge[0])
            # Keep the stored score consistent, so the forecast itself must fail.
            row[6] = sum(e[6] * e[7] for e in row[8])
            with self.assertRaisesRegex(ValueError, failure):
                m.measure(rows)
