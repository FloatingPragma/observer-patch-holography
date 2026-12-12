"""Discriminating controls for the released two-receiver comparison."""

import unittest
import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_23.released_kernel import read


class Kernel(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((read.HERE / "records.json").read_bytes())
        self.work = json.loads((read.HERE / "work.json").read_bytes())

    def test_replay(self):
        r = read.run()
        old = json.loads((read.HERE / "comparison.json").read_bytes())
        self.assertEqual(r["arms"], old["arms"])
        self.assertEqual(r["prices"], old["prices"])
        self.assertLess(r["max_forecast"], 2e-9)
        self.assertLess(r["max_rotated"], 1e-10)

    def test_erasure_sign(self):
        for c, expected in ((4, 0.29715), (16, -0.92165)):
            arms = [a for a in self.data["bank"] if a[:2] == [1, c]]
            z = []
            for i, _, k, raw, mark, *_ in arms:
                q = np.array(raw).reshape(4, 4, 3, 3)[:, :, 0, 0].T / 1e12
                a, h = read.decode(q)
                self.assertTrue(0.015 < h[1] < 0.022)
                self.assertGreater(abs(a[2]), 0.24)
                marked, _ = read.decode(np.array(mark).reshape(4, 4).T / 1e12)
                np.testing.assert_allclose(marked[1:], a[0], atol=1e-10, rtol=0)
                z.append(a)
            phase = -np.angle(z[1] / z[0])
            self.assertAlmostEqual(phase[2] / phase[0], expected, places=5)
            self.assertGreater(phase[1] / phase[0], 0.95)

    def test_false_propagation(self):
        for h in self.data["impulses"]:
            h[0][1] = round(h[0][1] * 1.05)
        with self.assertRaises(AssertionError):
            read.compare(self.data)

    def test_connected_signal(self):
        # Preserve both marginals in this changed joint table.
        bank = self.data["bank"]
        t = next(a for a in bank if a[:3] == [1, 16, 1])[3]
        a = np.array(t[0]).reshape(3, 3)
        d = np.array([[1, -1, 0], [-1, 1, 0], [0, 0, 0]]) * 10**8
        assert np.min(a + d) > 0
        t[0] = (a + d).flatten().tolist()
        with self.assertRaises(AssertionError):
            read.compare(self.data)

    def test_price(self):
        self.work["prices"][-1][-1] += 10**6
        with self.assertRaises(AssertionError):
            read.energy(self.data, self.work)

    def test_receiver_age(self):
        self.data["ticks"] -= 1
        with self.assertRaises(AssertionError):
            read.compare(self.data)


if __name__ == "__main__":
    unittest.main()
