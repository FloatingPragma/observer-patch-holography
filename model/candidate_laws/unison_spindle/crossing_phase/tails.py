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
