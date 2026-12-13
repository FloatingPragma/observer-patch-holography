"""Run with unittest in this directory or pytest from the repository root."""

import json
import unittest
from pathlib import Path

if __package__:
    from .infer import acquire, F, infer, MANIFEST
else:
    from infer import acquire, F, infer, MANIFEST


class Quiet(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not MANIFEST.is_file():
            raise unittest.SkipTest("requires the local Level 202 archive manifest")
        cls.patches, cls.meters, _ = acquire()
        cls.catalogue = json.loads(
            (Path(__file__).parent / "decisions.json").read_text()
        )

    def problem(self, name):
        idx = next(
            i
            for i, p in enumerate(self.patches)
            if "-".join(map(str, p["ids"][:2])) == name
        )
        p = self.patches[idx]
        private = {"ids", "complete", "left", "right", "corners", "before", "taps"}
        meta = {k: p[k] for k in private}
        return meta, {int(i): F(v) for i, v in self.meters[idx].items()}

    def test_blank_and_partner(self):
        p, r = self.problem("38077-38078")
        self.assertEqual(r[5], F(1, 3))
        self.assertEqual(infer(p, r)["targets"][0]["possible"], [0])
        self.assertEqual(infer(p, {i: 0 for i in r})["targets"][0]["possible"], [-3])
        r[5] *= -1
        with self.assertRaises(ValueError):
            infer(p, r)

    def test_hidden_pair(self):
        p, r = self.problem("1183374-1187182")
        d = infer(p, r, True)
        self.assertTrue(all(t["possible"] == [-3, 0] for t in d["targets"]))
        self.assertEqual(len(d["targets"]), 2)
        self.assertEqual(len(d["menus"][d["observed"]]), 2)

    def test_no_leak(self):
        for p, raw in zip(self.patches, self.meters, strict=True):
            for k in raw:
                self.assertEqual(p["taps"][int(k)][6:], [0, 0, 0])
                self.assertEqual(p["e"][int(k)], 0)
        base = self.catalogue["strict_contacts"]
        self.assertEqual(
            (base["all"], base["identified"], base["always"]), (481, 455, 444)
        )
        self.assertEqual(
            self.catalogue["extended"]["strict_contacts"]["identified"], 459
        )

    def test_ledger(self):
        here = Path(__file__).parent
        votes = {}
        for _, _, a, b, zero, *_ in self.catalogue["extended"]["rows"]:
            if zero is not None:
                self.assertEqual(votes.setdefault((a, b), zero), zero)
        self.assertEqual(len(votes), 459)
        for r in json.loads((here / "later.json").read_text()):
            if len(r["later"]) == 1:
                a, _, _, b, *_ = r["target"]
                votes[tuple(sorted((a, b)))] = a if r["later"][0] == 0 else b
        self.assertEqual(len(votes), 463)
        pairs = json.loads((here / "complement.json").read_text())
        self.assertEqual(len(pairs), 9)
        for r in pairs:
            for (a, _, _, b, *_), q in zip(
                r["addresses"], [r["added"], r["predicted"]], strict=True
            ):
                votes[tuple(sorted((a, b)))] = a if q == 0 else b
        self.assertEqual(len(votes), 481)
        for p in self.patches:
            for i, t in enumerate(p["taps"]):
                if p["left"][i] < 2 and t[8]:
                    self.assertEqual(
                        votes[tuple(sorted((t[0], t[3])))],
                        t[0 if p["e"][i] + p["before"][i] == 0 else 3],
                    )
