"""Check the rule by enumerating the random choices, including draws of occupied records."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, fsum, log

import pytest

from .pairing import count_law, moments, pair, reconstruct, slots


def outcomes(word, idle=0):
    # At arrival i all i + idle indices are equally likely for every history.
    for tape in product(*(range(idle + i + 1) for i in range(len(word)))):
        choices = iter(tape)
        yield pair(word, lambda k: next(choices), idle=idle)


@pytest.mark.parametrize("idle, limit", [(0, 6), (2, 5)])
def test_every_draw_and_order(idle, limit):
    for size in range(limit + 1):
        for word in product("+-", repeat=size):
            m = word.count("+")
            distribution = Counter(map(len, outcomes(word, idle)))
            total = factorial(size + idle) // factorial(idle)
            pmf = count_law(m, size - m, idle=idle)
            assert sum(pmf) == 1
            assert sum(distribution.values()) == total
            assert all(distribution[c] == p * total for c, p in enumerate(pmf))


def test_forward_step_and_moments():
    for m, n, d in product(range(13), range(13), (0, 1, 5, 23)):
        pmf = count_law(m, n, idle=d)
        mean, var = moments(m, n, idle=d)
        assert sum(c * p for c, p in enumerate(pmf)) == mean
        assert sum((c - mean) ** 2 * p for c, p in enumerate(pmf)) == var
        later = [F(0)] * (min(m + 1, n) + 1)
        for c, p in enumerate(pmf):
            hit = p * F(n - c, m + n + d + 1)
            later[c] += p - hit
            if hit:
                later[c + 1] += hit
        assert tuple(later) == count_law(m + 1, n, idle=d)
        assert pmf == count_law(n, m, idle=d)


def test_count_entropy_at_the_centre():
    # Multiply count probabilities by t**c, then normalize. Reciprocity under
    # t -> 1/t preserves entropy, even though the mean moves at first order.
    for m in range(1, 21):
        pmf = count_law(m, m)
        assert pmf == pmf[::-1]
        mean, var = moments(m, m)
        assert var > 0
        tangent = tuple((k - mean) * p for k, p in enumerate(pmf))
        assert tangent == tuple(-v for v in reversed(tangent))
        assert sum(k * v for k, v in enumerate(tangent)) == var


def test_retaining_words_with_correlated_marks():
    # Keep the word itself, so equal counts with different outcomes stay distinct.
    pmf = count_law(3, 5)
    mean = moments(3, 5)[0]
    for p in (F(1, 4), F(1, 2)):
        u = F(1, 12)
        reference, changed = [], []
        for c, mass in enumerate(pmf):
            for word in product((0, 1), repeat=c):
                k = sum(word)
                reference.append(mass * p**k * (1 - p) ** (c - k))
                # With probability 1/2 share one draw across the whole word.
                q = p + u
                shared = (q if k == c else 0) + (1 - q if k == 0 else 0)
                changed.append(mass * (shared + q**k * (1 - q) ** (c - k)) / 2)
        assert sum(reference) == sum(changed) == 1
        response = fsum(
            (r - s) * log(r) for r, s in zip(reference, changed, strict=True)
        )
        assert response == pytest.approx(mean * u * log((1 - p) / p), abs=1e-14)


def test_order_independence_stops_at_the_count():
    tally = Counter(outcomes("+-+"))
    assert tally == {((0, 1),): 3, ((1, 2),): 1, (): 2}
    assert sorted(map(len, outcomes("+-+"))) == sorted(map(len, outcomes("++-")))
    # Stop on the first hit. Every two-record completion has one pair.
    stopped = Counter()
    for tape in product(range(1), range(2), range(3)):
        choose = iter(tape)
        if pair("+-", lambda k: next(choose)):
            stopped[2, 1] += 1
        else:
            replay = iter(tape)
            stopped[3, len(pair("+-+", lambda k: next(replay)))] += 1
    assert stopped == {(2, 1): 3, (3, 0): 2, (3, 1): 1}
    assert moments(1, 1)[0] == F(1, 2)


def test_round_trip_scale_and_chord():
    # R=5, r=3, unit ticks. Compare a diameter and a transverse chord.
    assert 2 * moments(10, 10)[0] == 10  # proposed centre vs R/2 = 5/2
    assert moments(4, 16)[0] / 2 == F(8, 5)
    assert moments(8, 8)[0] / 2 == 2
    for m, n in [(4, 16), (8, 8)]:
        assert moments(m, n, idle=slots(m, n, 20))[0] / 2 == F(8, 5)
    with pytest.raises(ValueError):
        slots(4, 16, 19)
    with pytest.raises(ValueError):
        pair("+-", lambda k: k)
    with pytest.raises(ValueError):
        pair("+?", lambda k: 0)
    with pytest.raises(ValueError):
        moments(1, -1)


def test_withheld_return_and_common_delay():
    # A synthetic ball in units of half a round-trip tick. No axis is radial.
    axes = [(47, 179), (25, 355), (47, 179)]
    ball = reconstruct(axes)
    assert ball.delay == 3
    assert ball.projection == (66, 165, 66)
    assert ball.diameter_squared == 418**2
    assert ball == reconstruct(axes, delay=3)
    bearing = (F(-6, 11), F(7, 11), F(6, 11))
    assert ball.predicts(bearing, (35, 245))
    assert not ball.predicts(bearing, (245, 35))  # equal product, wrong sign
    assert not ball.predicts(bearing, (36, 246))  # equal difference, wrong delay
    for a, b in axes + [(35, 245)]:
        m, n = a - 3, b - 3
        assert moments(m, n, idle=slots(m, n, 418))[0] / 2 == F(88**2, 836)


def test_fail_closed_and_ambiguous():
    with pytest.raises(ValueError, match="undetermined"):
        reconstruct([(9, 9)] * 3)
    assert reconstruct([(9, 9)] * 3, delay=1).diameter_squared == 16**2
    assert reconstruct([(9, 9)] * 3, delay=2).diameter_squared == 14**2
    with pytest.raises(ValueError, match="Inconsistent"):
        reconstruct([(9, 9), (8, 10), (9, 9)])
    with pytest.raises(ValueError, match="Inconsistent"):
        reconstruct([(47, 179), (25, 355), (47, 178)])
    with pytest.raises(ValueError, match="positive"):
        reconstruct([(9, 9)] * 3, delay=9)
    with pytest.raises(ValueError, match="bearing"):
        reconstruct([(9, 9)] * 3, delay=0).predicts((1, 1, 1), (9, 9))
