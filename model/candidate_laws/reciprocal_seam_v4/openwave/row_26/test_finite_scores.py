"""Exact copy bounds for an affine launch, including every failed trial."""

from fractions import Fraction as F
from itertools import product
from math import prod

H = F(1, 20)
SIX = tuple(j * H for j in (1, -1, 2, -2, 4, -4))
SEVEN = (*SIX, H / 2)


def target(t, b):
    # Arbitrary nonzero overall scale and pedestal for the algebraic control.
    return 7 - 2 * (1 + b * t) / t**2


def derivative(x):
    return -prod(1 - x / t for t in SEVEN if t != x) / x


def apparatus(knots, b, toss=False):
    """Fixed signed scores. Each Lagrange factor gets a fresh binary report."""
    n = len(knots) - 1
    table = []
    for word in product((-1, 1), repeat=n):
        keep = prod(F(1, 2) - d * b / 16 for d in word) if toss else F(1)
        score = F(0)
        for x in knots:
            others = [y for y in knots if y != x]
            basis = prod(
                (F(d, 2) - y) / (x - y) for d, y in zip(word, others, strict=True)
            )
            success = (1 - b * x / 4) ** 4 / 16 if toss else 1
            score += target(x, b) * success * basis / keep
        table.append((word, keep, score))

    def read(t):
        accepted = total = F(0)
        for word, keep, score in table:
            probability = prod(F(1, 2) + d * t for d in word)
            accepted += probability * keep
            total += probability * keep * score
        return accepted, total / accepted

    return read


def test_sharp_unconditional_and_conditional_constructions():
    for b in (F(1), F(13, 7), F(3)):
        five = apparatus(SIX, b)
        six = apparatus(SEVEN, b)
        four = apparatus(SIX[:5], b, toss=True)
        for t in SEVEN:
            y = target(t, b)
            assert six(t) == (1, y)
            if t in SIX:
                assert five(t) == (1, y)
                assert four(t) == ((1 - b * t / 4) ** 4 / 16, y)
            else:
                assert five(t)[1] != y != four(t)[1]


def test_odd_contrast_and_success_bound():
    def contrast(f):
        return sum(
            c * (f(t) - f(-t)) / 2 for c, t in zip((16, -10, 1), SIX[::2], strict=True)
        )

    for d in range(5):
        assert contrast(lambda t: t**d) == 0
    assert contrast(lambda t: F(1) / t) == 45 / (4 * H)

    # Interpolation at 0 and the seven nonzero settings, differentiated at 0.
    for d in range(8):
        rhs = -sum(t**d / (t**2 * derivative(t)) for t in SEVEN)
        assert rhs == 40 * (d == 0) + (d == 1)


def test_common_word_bound():
    # Pad to five by ignoring extra copies. Every ratio is affine in b.
    costs = {}
    for i in range(6):
        for j in range(6 - i):
            k = 5 - i - j
            costs[i, j, k] = sum(
                (1 + 3 * x) ** i * (1 + x) ** j * (1 - 2 * x) ** k / abs(derivative(x))
                for x in SEVEN
            )
    assert len(costs) == 21
    assert costs[5, 0, 0] == F(45419531, 283500000)
    for b in (1, 3):
        best = (55 + b) / costs[5, 0, 0]
        assert F(34954, 100) < best < 363
        for (i, j, k), cost in costs.items():
            if i != 5:
                assert (40 + b + 3 * i + j - 2 * k) / cost > best
        assert abs(target(SEVEN[-1], b) - target(4 * H, b)) / 2 > 2 * best


def test_approach_with_finite_signed_scores():
    # Pass means first mode. Keep every all-pass word and a small fraction
    # of each other word. Interpolate the numerator on six settings only.
    for b in (F(1), F(13, 7), F(3)):
        limit = 2 * (55 + b) / F(45419531, 283500000)
        previous = None
        for keep in (F(1, 100), F(1, 10**6), F(1, 10**12)):

            def success(x):
                return keep + (1 - keep) * ((1 + 3 * x) * F(1, 4)) ** 5

            error = (
                2
                * ((40 + b) * success(0) + 15 * (1 - keep) / 1024)
                / sum(success(x) / abs(derivative(x)) for x in SEVEN)
            )
            assert error > limit
            if previous is not None:
                assert error < previous
            previous = error
            expected = {
                x: target(x, b) - (error if derivative(x) > 0 else -error)
                for x in SEVEN
            }
            table = []
            for word in product((0, 1), repeat=5):
                accept = 1 if all(word) else keep
                score = F(0)
                for x in SIX:
                    nodes = [y for y in SIX if y != x]
                    basis = prod(
                        (F(4 * d - 1, 3) - y) / (x - y)
                        for d, y in zip(word, nodes, strict=True)
                    )
                    score += expected[x] * success(x) * basis / accept
                table.append((sum(word), accept, score))
            for x in SEVEN:
                p = (1 + 3 * x) / 4
                got = sum(
                    p**n * (1 - p) ** (5 - n) * accept * score
                    for n, accept, score in table
                )
                assert got / success(x) == expected[x]
        assert previous - limit < F(1, 10**5)
