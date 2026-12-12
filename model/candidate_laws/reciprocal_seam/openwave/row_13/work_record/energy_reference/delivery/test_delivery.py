"""Independent checks of the conserving extension and actual pulse sizes."""

from fractions import Fraction as F
import json
from math import pi
import unittest

import numpy as np
from scipy.linalg import expm

from . import blocks
from . import check as d


class Delivery(unittest.TestCase):
    def test_block_conservation(self):
        # Deliberately keep two unequal spacings with a nonzero remainder.
        f = F(9, 4)
        grad = (0, 1)
        levels, pieces = blocks.finite_example(2, f, grad, 2, 5, 0.31 + 0.06j)
        energies = [
            F(grad[tag] + b, 2) + n * f + k * (f - 2) for tag, n, b, k in levels
        ]
        touched = set()
        for left, right, V in pieces:
            self.assertTrue(touched.isdisjoint(left + right))
            touched.update(left + right)
            self.assertEqual(len({energies[i] for i in left + right}), 1)
            np.testing.assert_allclose(V.conj().T @ V, np.eye(3), atol=1e-14)
        use = {(0, 0, b, k) for b in range(10, 19) for k in range(3, 7)}
        self.assertFalse(use - {levels[i] for i in touched})
        # Keeping the battery fixed would violate the same test.
        self.assertNotEqual(
            energies[levels.index((0, 0, 12, 4))], energies[levels.index((1, 1, 12, 4))]
        )

    def test_ladders(self):
        for width, offset in [(d.WIDTH, d.N), (64, 15)]:
            a = np.array(
                [blocks.sine(i, offset, width) for i in range(width + 2 * offset + 1)]
            )
            self.assertAlmostEqual(a @ a, 1)
            for j in range(1, offset + 1):
                self.assertLess(np.linalg.norm(np.roll(a, j) - a), pi * j / width)
        b = (65, 40, 35)
        x = blocks.column_energy(22, [11, 13], [1, 0])
        y = blocks.column_energy(34, [11, 13], [0, 2])
        z = blocks.column_energy(18, [11, 13], [3, 1])
        self.assertEqual(
            blocks.output_index(blocks.output_index(b, x, y), y, z),
            blocks.output_index(b, x, z),
        )

    def test_every_bright_block(self):
        data, g = d.c.source()
        C, k = d.c.pairs.chart(g)
        lam, V = np.linalg.eigh((C / np.array(k) * 6 @ C.T).astype(float))
        omega = np.sqrt(lam[-26:] * (1 - lam[-26:] / 36))
        edges = sorted(g.edges)
        words = list(d.c.sharp_words(1))
        sizes = set()
        routes = json.loads(d.c.arms.SRC.read_bytes())["positive"]["assignments"]
        for i, j, one, two in routes:
            row = dict(zip(data["positive"]["sites"], words[j], strict=True))
            for command in (one, two):
                impulse = np.zeros(len(edges))
                for a, b in command:
                    u, v = row.get(a, 0), row.get(b, 0)
                    impulse[edges.index((a, b))] = v - u
                    row[a], row[b] = v, u
                sizes.add(
                    float(np.linalg.norm((impulse @ V[:, -26:]) / np.sqrt(36 * omega)))
                )
        self.assertIn(0.0, sizes)
        self.assertAlmostEqual(max(sizes), 0.28532503769, places=9)
        for amplitude in sizes:
            a = np.diag(np.sqrt(np.arange(1, 60)), 1)
            full = expm(amplitude * (a.T - a))
            for j in range(d.N + 1):
                compressed, U = blocks.block(amplitude, j)
                np.testing.assert_allclose(
                    compressed, full[: j + 1, : j + 1], atol=5e-14
                )
                np.testing.assert_allclose(U.T @ U, np.eye(j + 1), atol=5e-14)
                defect = U - compressed
                # Polar error dominated by the norm of the missing tail.
                H = np.eye(j + 1) - compressed.T @ compressed - defect.T @ defect
                self.assertGreater(np.linalg.eigvalsh(H)[0], -1e-13)

    def test_replay_and_battery_control(self):
        r = json.loads(d.OUT.read_bytes())
        self.assertEqual(r, d.run())
        factor = r["probability_and_score_scale"]
        self.assertGreater(r["conditional_score"][0], 7 * factor)
        self.assertLess(r["contribution_per_herald"][1], 0.317 * factor)
        self.assertLess(F(r["initial_capacity_upper"]), 202)
        self.assertEqual(r["route_copy_score"], 0)
        self.assertGreater(r["intact_chosen_control_lower"], 7999999 * factor // 10**6)
        old = json.loads(d.c.OUTPUT.read_bytes())["bounds"][0]
        self.assertLess(old["ladder_upper_millionths"], 5022000)


if __name__ == "__main__":
    unittest.main()
