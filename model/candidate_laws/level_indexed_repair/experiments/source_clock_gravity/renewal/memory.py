"""Independent finite-memory clock analysis with rational transition probabilities."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product


def ticks(m, d):
    """Exact rate on a ring of m differences. The reset is a visit to zero."""
    assert m >= 1 and 0 <= d <= 1
    # Cancel square roots in sqrt(d) * ((1+sqrt(d))^m + (1-sqrt(d))^m)
    # divided by ((1+sqrt(d))^m - (1-sqrt(d))^m).
    even, odd = Q(1), Q(0)
    for _ in range(m):
        even, odd = even + d * odd, even + odd
    return even / odd


def exact_return(m, d):
    """Solve (I-K)w = 1 until first tick, including the first couple."""
    eq = []
    for i in range(m):
        row = [Q(0)] * m + [Q(1)]
        row[i] = Q(1)
        for a, b in product(range(2), repeat=2):
            k = (i + a - b) % m
            if k:
                row[k] -= (1-d) / 4
        eq.append(row)
    for i in range(m):
        eq[i] = [v / eq[i][i] for v in eq[i]]
        for j in range(m):
            if j != i:
                eq[j] = [v - eq[j][i]*u for v, u in zip(eq[j], eq[i])]
    return 1 / eq[0][-1]


def factors(yes, no):
    """Return admission probability, conditional mismatch and squared raw rate."""
    q = Q(2, 3) * (yes + no)
    d = 2 * yes * no / (yes + no)**2
    return q, d, q*q*d / 4


def reversed_walk(d, steps):
    """Expected ticks over a fixed horizon for the two different rules.

    A running sum returns to the level at the last tick exactly when
    the current increment sequence sums to zero. A reset on mismatch
    starts a new path. Enumerate probabilities, avoiding a long-run fit.
    """
    law = {(0, frozenset()): Q(1)}
    tally = coverage = Q(0)
    for _ in range(steps):
        new = defaultdict(Q)
        for (path, seen), p in law.items():
            coverage += p * (path not in seen)
            tally += p * d
            new[0, frozenset()] += p * d
            for move, weight in [(-1, Q(1, 4)), (0, Q(1, 2)), (1, Q(1, 4))]:
                prob = p * (1-d) * weight
                new[path + move, seen | {path}] += prob
                tally += prob * (path + move == 0)
        assert sum(new.values()) == 1
        law = new
    return tally, coverage


def check():
    low = factors(Q(2, 9), Q(2, 9))
    high = factors(Q(4, 9), Q(1, 9))
    assert high[1] / low[1] == Q(16, 25) and high[2] == low[2] == Q(8, 729)
    assert factors(Q(7, 9), Q(2, 9))[2] / factors(Q(5, 9), Q(4, 9))[2] == Q(7, 10)
    assert high[0] * ticks(3, high[1]) / (low[0] * ticks(3, low[1])) == Q(343, 332)
    for d in (Q(0), Q(1, 2), Q(8, 25), Q(40, 81), Q(28, 81), Q(1)):
        for m in range(1, 12):
            assert exact_return(m, d) == ticks(m, d)
        # Reversal identifies probabilities with a one-couple boundary shift.
        t, c = reversed_walk(d, 9)
        next_t, next_c = reversed_walk(d, 10)
        assert t <= c <= t + 1 and 0 <= next_t - t <= 1
        assert next_c == 1 + t
    return low, high


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
