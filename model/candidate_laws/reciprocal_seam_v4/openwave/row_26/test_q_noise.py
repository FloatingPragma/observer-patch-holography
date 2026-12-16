"""Exact finite readout controls after recovery of the two Q trits."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product

HALF = F(1, 2)
SIGNS = (-1, 1)


def words(p):
    # AD, AC, BD, BC. Coordinates are Q then BK.
    return {(0, 1): (1 - p) / 2, (1, 0): p / 2, (-1, 0): p / 2, (0, -1): (1 - p) / 2}


def test_paired_means_with_unknown_word_dependent_spread():
    for p in (F(0), F(1, 4), HALF, F(3, 4), F(1)):
        xx = yy = raw = noise = paired = wrong_pair = 0
        for (x, y), prob in words(p).items():
            f, g = 3 * x + y, 3 * x - y
            assert f**2 == g**2 == 1 + 8 * x**2
            assert f * g == 10 * x**2 - 1
            xx += prob * x**2
            yy += prob * y**2
            for i, j in product(SIGNS, repeat=2):
                a, b = (4 + f) * i, (5 - g) * j
                raw += prob * (f + a) ** 2 / 4
                noise += prob * a**2 / 4
                paired += prob * (f + a) * (g + b) / 4
            for (s, t), other in words(p).items():
                wrong_pair += prob * other * f * (3 * s - t)
        assert xx == p == 1 - yy
        assert raw - noise == 1 + 8 * p
        assert paired == 10 * p - 1
        assert wrong_pair == 0  # independent launches lose the common word


def test_conditional_mean_budget_with_zero_conditional_covariance():
    # Rounded upper limits from the two panel rows in q_snapshot.json.
    u, v = F(1693335, 10**9), F(13918286, 10**9)
    worst = max(
        abs((3 * x + y + i * u) * (3 * x - y + j * v) + 1 - 10 * x**2) / 10
        for x, y in words(HALF)
        for i, j in product(SIGNS, repeat=2)
    )
    assert worst == (3 * u + 3 * v + u * v) / 10 < F("0.004686")


def test_same_full_blank_and_output_laws():
    uniform = dict.fromkeys(product((-HALF, HALF), repeat=2), F(1, 4))
    for p in (F(0), F(1, 4), HALF, F(3, 4), F(1)):
        blank, seen = defaultdict(F), defaultdict(F)
        for (x, y), prob in words(p).items():
            if not prob:
                continue
            for sign in SIGNS:
                a = -HALF * x if x else HALF * sign
                b = -HALF * y if y else HALF * sign
                blank[a, b] += prob / 2
                seen[x + a, y + b] += prob / 2
        assert blank == seen == uniform


def test_independent_array_noise_can_still_hide_the_slope():
    # The entire *noise* law is a fixed product after averaging over the word.
    for p in (F(1, 4), F(2, 5), HALF, F(3, 4)):
        blank = defaultdict(F)
        moments = [F()] * 7
        for (x, y), prob in words(p).items():
            r = 2 * prob
            c = (HALF - r) / (2 * r)
            for a, b, d, e in product(SIGNS, repeat=4):
                weight = prob * (1 + c * (x * (a + d) + y * (b + e))) / 16
                assert weight >= 0
                blank[a, b, d, e] += weight
                u, v, s, t = x + a, y + b, x + d, y + e
                f, g = 3 * u + v, 3 * s - t
                for i, value in enumerate(
                    (u**2 - 1, t**2 - 1, u * s, v * t, f * g, f**2 - 10, g**2 - 10)
                ):
                    moments[i] += weight * value
        assert blank == dict.fromkeys(product(SIGNS, repeat=4), F(1, 16))
        assert moments == [HALF, HALF, HALF, HALF, 4, 5, 5]
