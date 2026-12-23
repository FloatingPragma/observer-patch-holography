"""Follow-up to the fixed Chernoff calculation. Compare tails with exact integers."""

from fractions import Fraction


def upper_tail(n, k, p):
    """Pr[Binomial(n,p) >= k] on rational inputs, with no floating arithmetic."""
    if not (0 < p < 1 and 1 <= k <= n):
        raise ValueError("invalid binomial arguments")
    a, b = p.numerator, p.denominator - p.numerator
    term = total = a**n
    for j in range(n, k, -1):
        term, remainder = divmod(term * j * b, (n - j + 1) * a)
        if remainder:
            raise ArithmeticError("nonintegral binomial mass")
        total += term
    return Fraction(total, (a + b) ** n)


def check(n, k):
    """Bounds for the reported count. See TAIL.md for the unequal-rate argument."""
    # Conservative rounding at the opening, the null edge and the trial endpoint.
    eps = Fraction(234, 10**9)
    opening = Fraction(121961, 10**6) + eps
    slope = Fraction(149, 1000)
    half = Fraction(82954, 10**6)
    lower = Fraction(8379, 10**5)
    limit = (opening - lower) / slope
    assert opening - slope * Fraction(314159, 10**5) / 12 < half
    assert limit < Fraction(2562, 10000)
    assert k > n * lower + 2 and half < lower
    # Invert the lower tail at the other end by counting negatives instead.
    low_opening = Fraction(121960, 10**6) - eps
    return (
        upper_tail(n, k, half),
        upper_tail(n, k, lower),
        upper_tail(n, n - k, 1 - low_opening),
    )


def confirmation(n, k):
    """Fixed independent sample. Invert the monotone exact test on its stated grid."""
    if not 0 <= k <= n or n < 1:
        raise ValueError("invalid count")

    def bound(successes, rate):
        if successes <= n * rate + 2:
            return Fraction(1)
        return upper_tail(n, successes, rate)

    half = bound(k, Fraction(82954, 10**6))
    # Under opening, *each* probability lies in the same interval.
    # Monotonicity then suffices even for counts near the mean.
    high = upper_tail(n, k, Fraction(121962, 10**6)) if k else Fraction(1)
    low = upper_tail(n, n - k, 1 - Fraction(121959, 10**6)) if k < n else Fraction(1)
    grid = 100000
    left, right = 0, grid
    while right - left > 1:
        middle = (left + right) // 2
        if bound(k, Fraction(middle, grid)) < Fraction(1, 1000):
            left = middle
        else:
            right = middle
    lower = Fraction(left, grid)
    limit = (Fraction(121961234, 10**9) - lower) / Fraction(149, 1000)
    return dict(
        half_tail=float(half),
        reject_half=half < Fraction(1, 1000),
        opening_low_tail=float(low),
        opening_high_tail=float(high),
        reject_opening=min(low, high) < Fraction(1, 2000),
        lower=float(lower),
        upper_radians=float(limit) if limit >= 0 else None,
        empty_interval=limit < 0,
    )
