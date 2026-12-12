"""Full-energy checks without using the price recurrence."""

import json
from math import acos, cos, nextafter, sin, sqrt
import unittest
from unittest.mock import patch

import numpy as np

from . import work


class Work(unittest.TestCase):
    def test_background_and_reverse_crossing(self):
        seen = 0
        for row, p, j, w in work.cases():
            C = np.zeros((len(p["left"]), len(p["corners"])))
            for i, (x, y) in enumerate(zip(p["left"], p["right"], strict=True)):
                C[i, x] = 1
                if y >= 0:
                    C[i, y] -= 1
            A = np.array(p["corners"]) / 6
            for i in w:
                if i == j:
                    continue
                seen += 1
                raw, full = work.direct(p, j, w[j], i, w[i])
                # Columns below compare both launch directions. A common incoming
                # magnetic field perturbs the bill but cancels in the difference.
                E = np.tile(np.array(p["e"], float), (4, 1))
                E[:, i] = [0, w[i], 0, w[i]]
                E[:, j] = [0, 0, w[j], w[j]]
                B = np.tile(np.cos(np.arange(len(A))), (4, 1))
                J = np.zeros_like(E)
                J[:, j] = [w[j], w[j], -w[j], -w[j]]
                for n in range(17):
                    drive = B @ C.T

                    def H(F):
                        return (
                            np.sum(F * F - F * drive / 3, axis=1)
                            + np.sum(B * B * A, axis=1)
                        ) / 18

                    bills = H(E + J) - H(E)
                    np.testing.assert_allclose(
                        [bills[1] - bills[0], bills[2] - bills[3]],
                        float(full[n]),
                        rtol=0,
                        atol=2e-12,
                    )
                    B -= (E @ C) / A / 3
                    E += B @ C.T / 3
                self.assertNotEqual(raw[1], full[1])
                self.assertEqual(raw[1], 2 * full[1])
        self.assertEqual(seen, 14)

    def test_infinite_average(self):
        data = json.loads((work.HERE / "work.json").read_text())
        theta = acos(11 / 18)

        def electric(n):
            return 1 - cos(theta * n) + sqrt(7 / 29) * sin(theta * n)

        def full(n):
            return 0 if n == 0 else (electric(n) + electric(n - 1)) / 2

        for key, f in [
            ("electric_half", electric),
            ("work_half", full),
            ("late_work_half", lambda n: full(n + 1)),
        ]:
            q = data[key]
            result = (1 - q) * sum(q**n * f(n) for n in range(120))
            self.assertAlmostEqual(result, 0.5, places=13)
        self.assertLess(data["work_half"], 0.5315)
        self.assertGreater(data["work_half"], 0.5313)

    def test_receipt(self):
        self.assertEqual(work.run(), json.loads((work.HERE / "work.json").read_text()))

    def test_parent_replay(self):
        replay = json.loads((work.HERE / "result.json").read_bytes())
        expected = json.loads((work.HERE / "work.json").read_bytes())
        first = replay["comparisons"][0]
        first["worst"] = nextafter(first["worst"], 1)
        with patch.object(work.compare, "run", return_value=replay):
            self.assertEqual(work.run(), expected)
            with patch.dict(replay, half_q=nextafter(replay["half_q"], 1)):
                with self.assertRaises(AssertionError):
                    work.run()
            # Even an equivalent spelling of the recorded 1/9 must fail.
            with patch.dict(first, price1="2/18"):
                with self.assertRaises(AssertionError):
                    work.run()
