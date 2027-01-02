"""Exact examples for RATIO.md. The event selection is checked by motion.py."""

from fractions import Fraction as Q
from math import factorial

# (k,N) groups of bracketed returns in motion.py, not measured dates.
GROUPS = [(k, 102) for k in (22, 26, 28, 36, 40, 44)] + [
    (k, 101) for k in (22, 30, 42, 56)
]


def bounds(x, s, t):
    """Enclose the integral of exp(x*y) on [s,t] with a geometric tail."""
    x, s, t = Q(x), Q(s), Q(t)
    n = 14
    radius = abs(x) * max(abs(s), abs(t))
    assert t >= s and radius < n + 2
    poly = sum(
        x**i * (t ** (i + 1) - s ** (i + 1)) / factorial(i + 1) for i in range(n + 1)
    )
    err = (t - s) * radius ** (n + 1) / factorial(n + 1) / (1 - radius / (n + 2))
    return poly - err, poly + err


def endpoints(a, b, rho, length, x):
    """Which endpoint tests pass? Fail loudly on an uncertified rounding."""
    a, b, rho, length = map(Q, (a, b, rho, length))
    f = (rho * b - a) / (1 + rho)
    g = (a + length) / rho
    assert f > 0 and length > 0 and x >= 0

    def enough(s, t):
        if s > t:
            return False
        low, high = bounds(x, s, t)
        assert low >= length or high < length
        return low >= length

    return enough(0, f), enough(g, b)


def acceleration(x, k, n, error):
    """Adverse endpoints of six intervals around i-k on the clock of 19."""

    def integral(rate, s, t, upper):
        assert s < t
        value = min(t, 0) - min(s, 0)
        value += bounds(rate, max(s, 0), max(t, 0))[upper]
        assert value > 0
        return value

    a, c, d, f, g, h = (
        i - k + sign * error
        for i, sign in ((1, -1), (2, 1), (67, -1), (68, 1), (n - 1, -1), (n, 1))
    )
    y = (
        integral(x, f, g, False)
        * integral(-x, c, d, False)
        / (integral(-x, d, h, True) * integral(x, a, f, True))
    )
    return max(0, (y - 1) / (y + 1))


def check():
    a = b = Q(1)
    rho = Q(2)
    # Flat threshold and a control exclusive to each endpoint.
    assert endpoints(a, b, rho, Q(1, 3), 0) == (True, True)
    assert endpoints(a, b, rho, Q(167, 500), 0) == (False, False)
    assert endpoints(a, b, rho, Q(1, 2), 1) == (False, True)
    assert endpoints(a, b, Q(3), Q(21, 10), 5) == (True, False)

    x = Q(35974, 10**7)
    assert endpoints(a, b, rho, Q(167, 500), x) == (False, False)
    assert endpoints(a, b, rho, Q(167, 500), x + Q(1, 10**7)) == (False, True)

    # Earlier direct echoes, first with unequal gaps and then without a 21 ratio.
    z = Q(439, 100000)
    a, rho = Q(3, 4), Q(3, 2)
    f = (rho * b - a) / (1 + rho)
    assert f == Q(3, 10)
    for start, end, target in (
        (-Q(3, 2), -Q(599, 500), f),
        (-Q(201, 100), -Q(1), b),
    ):
        assert start < end <= -a
        assert bounds(z, start, end)[0] > bounds(z, 0, target)[1]
        assert bounds(2 * z, start, end)[1] < bounds(2 * z, 0, target)[0]

    for rate, delta, units in (
        (x, 0, 5156),
        (x, Q(1, 2), 603),
        (z, 0, 7286),
        (z, Q(1, 2), 2738),
    ):
        rates = {p: acceleration(rate, *p, delta) for p in GROUPS}
        p = min(rates, key=rates.get)
        assert p == (56, 101)
        assert units < rates[p] * 100000 < units + 1
        print(
            "Secant",
            rate,
            "tolerance",
            delta,
            "minimum at",
            p,
            f"acceleration above 0.{units:05d}",
        )
    assert all(acceleration(0, *p, 0) == 0 for p in GROUPS)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
