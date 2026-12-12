"""Separate probability, field and coherence checks."""

from copy import deepcopy
from hashlib import sha256
import json
from unittest import TestCase

import numpy as np
from . import read


class Radius(TestCase):
    def setUp(self):
        payload = (read.HERE / "records.json").read_bytes()
        self.d = json.loads(payload)
        self.digest = sha256(payload).hexdigest()

    def test_replay(self):
        saved = json.loads((read.HERE / "comparison.json").read_bytes())
        self.assertEqual(saved.pop("records_sha256"), self.digest)
        self.assertEqual(saved, json.loads(json.dumps(read.analyze(self.d))))

    def test_independent(self):
        # Reconstruct all six currents from cut charges only, with no staging.
        for run in self.d["runs"]:
            st = run["staging"]
            sites = {288, 291, 290, 481, 483, 480}
            (spare,) = sites.difference({288, 291, 480}, run["target"])
            columns = self.d["probes"] + [run["target"]]
            for bits, values in zip(self.d["outcomes"], st["currents"], strict=True):
                lower = [p[b] for p, b in zip(columns, bits, strict=True)]
                side = set(sites)
                cuts = {483: set(sites), 480: {480}}
                for x in (481, 290, 291, 288):
                    side = {v for v in side if v not in {480, 483}}
                    cuts[x] = side.copy()
                    side.remove(x)
                for (_, x), v in zip(st["inner"], values, strict=True):
                    self.assertEqual(
                        v,
                        3 * sum(t in cuts[x] for t in lower)
                        - int(run["control"] and spare in cuts[x]),
                    )

    def test_coherence(self):
        # Partial transpose on one probe and target given the other probe.
        r = self.d["runs"][12]
        self.assertEqual(r["target"], [290, 483])
        x = np.array(r["staging"]["currents"])
        costs = (x * x).sum(1)
        for t in self.d["times"]:
            psi = np.exp(-1j * costs * t / 108).reshape(2, 2, 2)[:, 0, :].flatten() / 2
            rho = np.outer(psi, psi.conj())
            neg = np.linalg.eigvalsh(
                rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
            )[0]
            _, power, w = read.measure(self.d, r, t)
            self.assertAlmostEqual(w, -4 * neg, 8)
            self.assertAlmostEqual(power[0] + 4 * neg**2, 1, 8)

    def test_faults(self):
        bad = deepcopy(self.d)
        bad["runs"][0]["staging"]["currents"][0][0] += 1
        with self.assertRaisesRegex(ValueError, "charge|cross-work"):
            read.analyze(bad)
        bad = deepcopy(self.d)
        bad["runs"][12]["counts"] = bad["runs"][13]["counts"]
        with self.assertRaisesRegex(ValueError, "profile"):
            read.analyze(bad)
        bad = deepcopy(self.d)
        bad["runs"][12]["counts"][4] = bad["runs"][12]["counts"][5]
        with self.assertRaisesRegex(ValueError, "profile"):
            read.analyze(bad)
