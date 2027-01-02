"""Rational bounds for LINEAR_WAIT.md. Run python3 -IBS linear_wait.py."""

from fractions import Fraction as Q


def check():
    # Standard rational enclosures for pi.
    lo, hi = Q(314, 100), Q(355, 113)
    delta = Q(1, 10000)
    coefficient = Q(32, 75)
    assert coefficient / hi > 1358 * delta
    assert coefficient / lo < Q(1, 2)

    cutoff = Q(1, 14)
    sine = lo / 24 - (hi / 24) ** 3 / 6
    assert sine > Q(13, 100)
    assert 2 * lo * sine**2 / 3 > Q(1, 30)
    assert 3 * hi / cutoff**2 == 588 * hi

    for n, slope, root in ((12, 8, Q(3, 100)), (10, 7, Q(33, 1000))):
        k = n - 1
        assert cutoff < lo / n
        # Upper bound for the loss of weight at zero.
        variance = Q(sum((i - j) ** 2 for i in range(n) for j in range(n)), 2 * n**2)
        assert variance == Q(n**2 - 1, 12)
        lower = 1 + k * (1 - (k * cutoff) ** 2 / 6) - hi * variance * cutoff
        assert lower > slope
        # If the constant 588*pi dominated, the upper bound would be too small.
        r_max = hi * delta / k
        assert 30 * r_max < root**2
        assert 588 * hi * r_max + root < Q(1, n)
        assert slope * (Q(1, n) - root) >= coefficient
        # Fourier clock plus a slow two-level system, in units pi*hbar.
        base = Q(k**2, n)
        for periods in (1, 2, 10000):
            steps = periods * n
            mean = sum(Q(2 * j, n) for j in range(n)) / n + Q(1, 2 * steps)
            x, y = k * mean, steps * mean
            assert x - base == x / (2 * y)
            assert x > base + min(delta, coefficient * x / (lo * y))
    print("Both clock bounds verified. A deadline ratio through 1358 suffices.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
