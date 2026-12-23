"""Identify local advances from consecutive raw triplets on two-band Hinge."""

from itertools import combinations_with_replacement
from math import gcd


def order(values):
    """Minimum exponent of three, with no count assigned to silence."""
    n = gcd(*values)
    if not n:
        return None
    d = 0
    while n % 3 == 0:
        n //= 3
        d += 1
    return d


def split(x, y, z, gain=14):
    return tuple(c - gain * b + 81 * a for a, b, c in zip(x, y, z, strict=True))


def slow(x, y, z, gain=14):
    a, b, c = split(x, y, z, gain)
    return order((a + b + c, a - b, b - c))


def symmetric(x, y):
    return order(
        tuple(
            y[i] * y[j] - 7 * (x[i] * y[j] + x[j] * y[i]) + 81 * x[i] * x[j]
            for i, j in combinations_with_replacement(range(3), 2)
        )
    )


def advance(window):
    """No slot numbers. Subtract another local reading to compare windows."""
    if len(window) == 4:
        a, b = [symmetric(window[i], window[i + 2]) for i in (0, 1)]
    elif len(window) == 6:
        a, b = [slow(*window[i::2]) for i in (0, 1)]
    else:
        raise ValueError("Use four or six consecutive triplets")
    return None if a is None or b is None else a + b


def certify(prefix):
    """Check the sufficient starting inequalities for each alternating stream."""
    if len(prefix) != 8:
        raise ValueError("The certificate needs eight triplets")
    long_ok, short_ok = True, True
    for j in (0, 1):
        a, b, c, d = prefix[j::2]
        order1, order2 = slow(a, b, c), slow(b, c, d)
        long_ok &= order1 is not None and order2 == order1 + 1
        fast0, fast1 = split(a, b, c, -6), split(b, c, d, -6)
        f, g = order(fast0), order(fast1)
        low, following = order(split(a, b, c)), order(split(b, c, d))
        power = symmetric(fast0, fast1)
        first = symmetric(a, b)
        short_ok &= (
            None not in (f, g, low, following, first)
            and f == g
            and f <= low
            and following == low + 1
            and (power is None or power > f + low)
            and first + 1 == f + low
        )
    return long_ok, short_ok


def phase_index(a, b, c):
    """Slow-band count, or the fast-only clock when the entire projection vanishes."""
    n = slow(a, b, c)
    if n is not None:
        return n
    q = symmetric(a, b)
    if q is None:
        raise ValueError("No excitation on this parity")
    return q // 4


def position(window):
    """Difference of positions counts triplets on one two-band home journal."""
    if len(window) != 6:
        raise ValueError("Use six consecutive triplets")
    return phase_index(*window[::2]) + phase_index(*window[1::2])
