"""Independent checks of the clock, sector phase, meter and baseline exclusions."""

import json
from unittest import TestCase
import numpy as np
from . import read


class PulseTests(TestCase):
    def setUp(self):
        self.r, self.p, self.e = [json.loads(x.read_bytes()) for x in read.FILES]
        for bank in self.e["banks"].values():
            del bank["blank"]

    def test_no_bridge(self):
        result = read.estimate(self.r, self.p, self.e)
        target = json.loads((read.HERE / "comparison.json").read_bytes())
        target.pop("source_sha256")
        self.assertEqual(target, result)
        for label, k in (("registered", 18), ("mixed", 18), ("changed", 27)):
            x = result["banks"][label]
            self.assertLess(abs(x["scale"] - 1 / (3 * k)), x["error"])
            self.assertTrue(
                all(t["wrong_appointment_error"] > 0.001 for t in x["probes"])
            )

    def test_price_units(self):
        # A changed reporting unit must never set the inferred action.
        for bank in self.p["banks"]:
            for rows in bank["counts"]:
                for row in rows:
                    row[1] *= 7
        out = read.estimate(self.r, self.p, self.e)
        self.assertAlmostEqual(out["banks"]["registered"]["scale"], 1 / 54, places=10)

    def test_control(self):
        bank = self.r["banks"]["registered"][0]
        bank["blanks"][0][1] = [self.r["unit"] // 2] * 2
        with self.assertRaisesRegex(ValueError, "unresolved fringe"):
            read.estimate(self.r, self.p, self.e)

    def test_appointment(self):
        bank = self.r["banks"]["registered"][0]
        bank["blanks"][2], bank["blanks"][-1] = bank["blanks"][-1], bank["blanks"][2]
        with self.assertRaisesRegex(ValueError, "held phase"):
            read.estimate(self.r, self.p, self.e)

    def test_spectral_response(self):
        # An independent normalization uses just the signed electric reports.
        bits = np.array(self.p["bits"])
        measured = np.asarray(self.p["banks"][1]["counts"])[:, :, 0] / self.p["unit"]
        p = -3 * (
            measured[:, bits[:, 0] == 1].mean(1) - measured[:, bits[:, 0] == 0].mean(1)
        )
        turns, _, _ = read.phases(self.r["banks"]["mixed"][1], self.r["unit"])
        ids = [self.p["ages"].index(t) for t in self.r["ages"]]
        np.testing.assert_allclose(turns, p[ids] / 54, rtol=0, atol=4e-12)
        with self.assertRaisesRegex(ValueError, "unresolved phase branch"):
            read.lift(-0.0078, -0.421, (0.03, 0.05))
