"""Exact count predictions and an independent test using opposed light returns."""

from dataclasses import dataclass
from fractions import Fraction
from math import comb


def _counts(*values):
    if any(type(x) is not int or x < 0 for x in values):
        raise ValueError("Counts must be nonnegative integers")


def pair(stream, draw, *, idle=0):
    """Run the rule. draw(k) selects one index in range(k), including occupied slots."""
    _counts(idle)
    free = [None] * idle
    pairs = []
    for sign in stream:
        if sign not in ("+", "-"):
            raise ValueError("Unknown stream")
        here = len(free)
        free.append(sign)
        j = draw(here + 1)
        if type(j) is not int or not 0 <= j <= here:
            raise ValueError("Invalid choice")
        if free[j] is not None and free[j] != sign:
            free[j] = free[here] = None
            pairs.append((j - idle, here - idle))
    return tuple(pairs)


def count_law(m, n, *, idle=0):
    """Exact masses in order of increasing count, including zero."""
    _counts(m, n, idle)
    denominator = comb(m + n + idle, m)
    return tuple(
        Fraction(comb(n, k) * comb(m + idle, m - k), denominator)
        for k in range(min(m, n) + 1)
    )


def moments(m, n, *, idle=0):
    """Mean and variance at fixed stream sizes."""
    _counts(m, n, idle)
    total = m + n + idle
    if not m or not n:
        return Fraction(0), Fraction(0)
    return Fraction(m * n, total), Fraction(
        m * n * (m + idle) * (n + idle), total**2 * (total - 1)
    )


def slots(m, n, diameter):
    """An extra comparison. Use only a diameter in the same round-trip tick units."""
    _counts(m, n, diameter)
    if diameter == 0 or diameter < m + n:
        raise ValueError("Incompatible diameter")
    return diameter - m - n


@dataclass(frozen=True)
class Ball:
    """Conditional reconstruction with three independently calibrated orthogonal axes."""

    delay: Fraction
    projection: tuple
    product: Fraction

    @property
    def diameter_squared(self):
        return 4 * (self.product + sum(x * x for x in self.projection))

    def predicts(self, direction, observed):
        """Check both returns at a further bearing without refitting anything."""
        if len(direction) != 3 or sum(x * x for x in direction) != 1:
            raise ValueError("Supply an exact unit bearing")
        m, n = observed
        _counts(m, n)
        x = sum(a * b for a, b in zip(self.projection, direction, strict=True))
        return (
            min(m, n) > self.delay
            and (m - self.delay) * (n - self.delay) == self.product
            and n - m == 2 * x
        )


def reconstruct(axes, *, delay=None):
    """Infer a common turnaround from unequal sums or use an independent measurement."""
    if len(axes) != 3:
        raise ValueError("Need three orthogonal axes")
    for m, n in axes:
        _counts(m, n)
    if delay is None:
        a, b = axes[0]
        for m, n in axes[1:]:
            if m + n != a + b:
                delay = Fraction(m * n - a * b, m + n - a - b)
                break
        else:
            if any(m * n != a * b for m, n in axes):
                raise ValueError("Inconsistent products")
            raise ValueError("Common delay is undetermined")
    else:
        _counts(delay)
        delay = Fraction(delay)
    if delay < 0 or any(min(axis) <= delay for axis in axes):
        raise ValueError("Need positive corrected returns and nonnegative delay")
    products = {(m - delay) * (n - delay) for m, n in axes}
    if len(products) != 1:
        raise ValueError("Inconsistent products")
    return Ball(delay, tuple(Fraction(n - m, 2) for m, n in axes), products.pop())
