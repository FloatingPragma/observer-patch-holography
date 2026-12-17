"""Exact first receptions, the unit-circle identity and a local clock test."""

from fractions import Fraction as F
from itertools import permutations

from sympy import cancel, symbols

from ...research.holography.common.settled.walk import survey
from .coherent_exit import exit_rate, home_mean


def test_reflection_identity():
    # f and b stand for F and its conjugate, with conjugate z = 1/z.
    z, f, b, a = symbols("z f b a")

    def update(t, x):
        return (1 + t * x) / (1 + a * t * x)

    def residual(v, w):
        return z * v - w - (z - 1) * v * w

    forward = update(z, f)
    backward = update(1 / z, b)
    denom = (1 + a * z * f) * (1 + a * b / z)
    assert cancel(denom * residual(forward, backward) - (1 - a) * residual(f, b)) == 0
    assert cancel(1 - a * update(1, f) - (1 - a) / (1 + a * f)) == 0
    # The sum with the pole removed equals the squared modulus plus F(1).
    c = symbols("c")
    mean = (z * f - c) / (z - 1) + (b / z - c) / (1 / z - 1)
    assert cancel(mean - f * b - c - residual(f, b) / (z - 1)) == 0


def test_guides():
    assert [exit_rate(d) for d in range(1, 9)] == [
        F(1),
        F(1, 2),
        F(1, 3),
        F(3, 10),
        F(5, 17),
        F(17, 58),
        F(29, 99),
        F(99, 338),
    ]
    arms = 0
    for names, ranks in survey.sources().values():
        layers = survey.register(names, ranks)
        for x, y in permutations(range(len(ranks)), 2):
            d = abs(y - x)
            for marked, target in [(False, exit_rate(d)), (True, F(1, d))]:
                lo, hi, _ = survey.excursion(layers, x, y, marked)
                assert lo <= target <= hi and hi - lo < F(1, 10**12)
            assert (exit_rate(d) == F(1, d)) == (d < 4)
            arms += 1
    assert arms == 114


def test_same_delays_and_home_clock():
    """Sum wave amplitudes at their own appointments, then square, on both long arms."""
    for names, ranks in survey.sources().values():
        layers = survey.register(names, ranks)
        period = len(layers)
        for x, y in [(0, len(ranks) - 1), (len(ranks) - 1, 0)]:
            step = 1 if y > x else -1
            d = abs(y - x)
            straight = sum(
                survey.next_at(layers, j, int(step == 1))[1] for j in range(x, y, step)
            )
            # Internal arrivals indexed by current contact and approach direction.
            pending = {
                (x + step, step): (survey.next_at(layers, x, int(step == 1))[1], 1 + 0j)
            }
            mass = far = mean = 0
            for n in range(1, 3001):
                following = {}
                for (j, dr), (time, amp) in pending.items():
                    if j in (x, y):
                        # The straight acknowledgement completes d periods.
                        count = time + (d * period - straight if j == y else 0)
                        assert 2 * count == period * (n + (d if j == y else 0))
                        p = abs(amp) ** 2
                        mass += p
                        if j == y:
                            far += p
                        mean += p * (count // period)
                        continue
                    for side in (0, 1):
                        k, delay = survey.next_at(layers, j, side)
                        when, acc = following.get((k, k - j), (time + delay, 0j))
                        assert when == time + delay
                        coin = (1 + 1j) / 2 if k - j == dr else (1 - 1j) / 2
                        following[k, k - j] = (when, acc + amp * coin)
                pending = following
            assert abs(1 - mass) < 1e-12
            assert abs(far - float(exit_rate(d))) < 1e-12
            assert abs(mean - float(home_mean(d))) < 1e-11
