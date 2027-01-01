"""Check radar formulas and identified observer dates. Run with python3 -IBS."""

import cmath
import math
from pathlib import Path
import runpy
import unittest

PI = math.pi


def delay(r, m, a=0.14, d=1.0):
    """Station at d and mirror at a. Integrate along both sides of the shell."""
    assert 2 * m < r < d and 0 < a < d
    q = max(a, r)
    inner = (q - a) / math.sqrt(1 - 2 * m / r)
    outer = d - q + 2 * m * math.log((d - 2 * m) / (q - 2 * m))
    return 2 * math.sqrt(1 - 2 * m / d) * (inner + outer)


def linear(r, m, a=0.14, d=1.0):
    assert a < r
    return 2 * (d - a) + 2 * m * (2 * math.log(d / r) + 1 - a / r - (d - a) / d)


def sinc(x):
    return math.sin(x) / x if x else 1.0


def pulse(t):
    # B=1 and centre frequency 3/2. Removable poles at +/- pi.
    envelope = (sinc((t - PI) / 2) + sinc((t + PI) / 2)) / 2
    return cmath.exp(-1.5j * t) * envelope / math.sqrt(PI)


class TestClock(unittest.TestCase):
    def test_reports(self):
        check = runpy.run_path(str(Path(__file__).with_name("records.py")))["check"]
        self.assertEqual(
            check(),
            {
                "histories": 40,
                "matched payments": 777176,
                "local operations": 1586904,
                "compared mark entries": 38064,
                "reports in 73 to 89": 85,
                "order-sensitive gaps": 85,
                "paired reports": 40,
                "crossing 88": 2,
                "wrong with old start": 40,
            },
        )

    def test_resolution(self):
        prev_bias, prev_split = math.inf, 0
        for i in range(3, 8):
            m = 10 ** (-i)
            B = m ** (-1.5)
            x, y = (delay(r, m) for r in (0.31, 0.68))
            self.assertEqual(delay(0.31, m, 0.8), delay(0.68, m, 0.8))
            split = B * (x - y) / PI
            bias = max(2 * B * abs(delay(r, m) - linear(r, m)) for r in (0.31, 0.68))
            self.assertGreater(split, 2 * prev_split)
            self.assertLess(bias, 0.5 * prev_bias)
            prev_bias, prev_split = bias, split
        self.assertLess(prev_bias, 0.02)
        self.assertGreater(prev_split, 1500)

    def test_sections(self):
        m = 0.001
        N = math.sqrt(1 - 2 * m)
        for r, beta, k in ((0.31, 0.002, -0.0007), (0.68, -0.001, 0.0004)):
            # t' = (1+beta)t + k*r on this window. Both sets of slices spacelike.
            self.assertLess(abs(k), 1 + beta)
            T = delay(r, m)
            start = 4.0
            events = [(start, 1), (start + T / (2 * N), 0.14), (start + T / N, 1)]
            a, b, c = [(1 + beta) * t + k * q for t, q in events]
            self.assertAlmostEqual(N * ((b - a) + (c - b)) / (1 + beta), T, places=13)
            self.assertGreater(abs(N * (c - start) / (1 + beta) - T), 1e-3)

    def test_analyser(self):
        # Measure time in inverse bandwidths. Check phase as well as visibility.
        shift = 400 * (delay(0.31, 0.001) - delay(0.68, 0.001))
        samples = 4096

        def overlap(t):
            bins = ((i + 0.5) / samples for i in range(samples))
            return (
                sum(
                    2 * math.sin(PI * x) ** 2 * cmath.exp(1j * (1 + x) * t)
                    for x in bins
                )
                / samples
            )

        self.assertAlmostEqual(overlap(0).real, 1.0)
        self.assertGreater(abs(overlap(shift).imag), 0.2)
        self.assertLess(abs(overlap(shift)), 0.99)
        mass = mean = variance = plus = 0.0
        cross = 0j
        for i in range(-16000, 16001):
            t = i / 8
            a, b = pulse(t - shift), pulse(t)
            density = abs(b) ** 2 / 8
            mass += density
            mean += t * density
            variance += t * t * density
            plus += abs(a + b) ** 2 / 32
            cross += a * b.conjugate() / 8
        self.assertAlmostEqual(mass, 1.0, places=8)
        self.assertAlmostEqual(mean, 0.0, places=11)
        self.assertAlmostEqual(variance, PI**2, delta=0.008)
        self.assertLess(abs(cross - overlap(shift)), 1e-8)
        self.assertAlmostEqual(plus, (1 + overlap(shift).real) / 2, places=8)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    unittest.main(verbosity=2)
