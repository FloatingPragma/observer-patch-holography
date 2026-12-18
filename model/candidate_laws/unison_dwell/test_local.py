"""Check the local readout, direction correction, reset boundary and replay."""
import json
from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np

from ..unison import candidate, observer
from . import local
from .action import Action


class LocalTests(unittest.TestCase):
    def test_noise_identity_and_direction(self):
        # Synthetic calibration with fixed incoming momentum, independently
        # sampled meter errors and a nonuniform endpoint exposure.
        rng = np.random.default_rng(622)
        n = 50000
        h, s = local.law.H, local.law.S
        g = np.array([1.4, -0.9])
        bits = np.tile([1., 0.], (n, 1))
        d = 1 - bits / 2
        p = np.tile([0., 3.], (n, 1))
        err = rng.normal(size=p.shape) / np.sqrt(2*s)
        kick = rng.normal(size=p.shape) * np.sqrt(s/2)
        loc = rng.normal(size=(n, 2)) / np.sqrt(s)
        delta = (h*d*p + kick) @ g + loc[:, 0] - loc[:, 1]
        q, signed = local.motion(delta, p + err, g, bits, .5)
        v = 2/s + (s/2)*(g @ g) + h*h/(2*s)*np.sum((d[0]*g)**2)
        expected = loc[:, 0] - loc[:, 1] + (kick - h*d*err) @ g
        np.testing.assert_allclose(q*np.sqrt(v), expected, atol=1e-12)
        self.assertLess(abs(q.var() - 1), .03)
        self.assertLess(abs(signed.mean()), .02)
        self.assertLess(np.mean(q*np.sign(err[:, 0])), -.025)

    def test_hand_does_not_reset_at_split(self):
        signs = np.array([0, 0, 0, 1, 0, -1])
        bits = np.zeros((6, 3))
        bits[:2] = 1
        when, prob = local.hand(signs, bits, .5)
        self.assertEqual(when.tolist(), [3, 5])
        np.testing.assert_allclose(prob, [.5, .25])
        scores = dict(u=np.ones(6), signed=np.ones(6), at=when, p=prob)
        self.assertEqual(local.stats([scores], "early")["signs"], 0)
        self.assertAlmostEqual(local.stats([scores], "late")["brier"], (.25+.5625)/2)
        _, impossible = local.hand(np.array([0]*5+[1]), np.zeros((6, 3)), .5)
        self.assertEqual(impossible[0], 0)

    def test_in_memory_replay(self):
        meter = Action()
        log, data, book = candidate.simulate(1, 2002, meter=meter, lab=meter,
                                             drift_share=meter.share)
        public = observer.delivered(log, data, book, 0, corner_bundle=True)
        with patch.object(local.read, "receive", return_value=public):
            row = local.observe(".", 1, 2002)
            pred = local.forecast(row, .5)
            saved = json.loads(Path(local.__file__).with_suffix(".json").read_text())
            first = saved["action"]["runs"][0]
            self.assertEqual(row["key"], first["key"])
            self.assertAlmostEqual(local.stats([pred], "late")["q2_per_write"],
                                   first["late"]["half"]["q2_per_write"], places=8)
            public[1]["lab"][0, 0, 0] ^= 1
            with self.assertRaisesRegex(ValueError, "earlier rate"):
                local.observe(".", 1, 2002)


if __name__ == "__main__":
    unittest.main()
