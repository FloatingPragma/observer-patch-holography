"""Direct Gaussian-integer propagation of owner words, apart from normalization."""

from fractions import Fraction as F
import json
from pathlib import Path

from . import entropy


def test_receipt():
    fixed = json.loads(Path(entropy.__file__).with_suffix(".json").read_bytes())
    assert entropy.read() == fixed
    assert F(fixed["full"]["all_counts"]["gap"]) > F(1, 20)


def test_complete_word():
    # Independent coordinates (0,16,12) and no symmetry reduction.
    amplitudes = {(1, 2, 3): (1, 0)}
    x, y = F(1), F(0)
    for n in range(257):
        p = [F(0)] * 3
        for (colour, _, _), (r, s) in amplitudes.items():
            p[colour - 1] += F(r * r + s * s, 2**n)
        assert sum(p) == 1
        assert max(abs(z - F(1, 3)) for z in p) >= F(32575, 589824)
        if n == 6:
            assert all(r * r + s * s > 0 for r, s in amplitudes.values())
            assert p == [F(5, 32), F(17, 64), F(37, 64)]
        c, t = ((1, 0), (0, 1), (-1, 0), (0, -1))[(n // 2) % 4]
        u, v = 4 * t + 2 * y, 4 * t - 4 * y
        assert p == [
            ((4 * c + 8 * x) ** 2 + u * u) / 144,
            ((4 * c - 4 * x + 3 * y) ** 2 + u * u) / 144,
            ((4 * c - 4 * x - 3 * y) ** 2 + v * v) / 144,
        ]
        out = amplitudes.copy()
        for (a, b, d), (r, s) in amplitudes.items():
            w = (a, d, b) if n % 2 == 0 else (b, a, d)
            z, h = out.get(w, (0, 0))
            out[w] = (z - s, h + r)
        amplitudes = out
        if n % 2:
            x, y = 3 * x / 4 - 7 * y / 16, x + 3 * y / 4
            assert 16 * x * x + 7 * y * y == 16
