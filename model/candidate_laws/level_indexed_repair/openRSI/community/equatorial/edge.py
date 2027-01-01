"""Check the finite branch identity, and estimate the asymptotic constants."""

from fractions import Fraction
from math import comb, exp, fsum, gamma, log, pi, sqrt


def signs(n):
    """Return each sum of n fair signs and its probability."""
    for positive in range(n + 1):
        yield 2 * positive - n, Fraction(comb(n, positive), 2**n)


def exits(n, depth, adaptive):
    """Conditional on equal first signs, give (radius squared, steps left) masses."""
    radius_sq = Fraction(4)
    mass = Fraction(1)
    remaining = n - 2
    branch = {}
    for j in range(depth):
        k = 2 + j
        a = Fraction(8 * (depth + 1), 2**depth)
        twice_projection = 2 * k
        if adaptive:
            twice_projection -= (2 ** (j - 1) if j else 1) * a
        assert 0 <= twice_projection and twice_projection**2 <= 4 * radius_sq
        mass /= 2
        remaining -= 1
        low = radius_sq + 1 - twice_projection
        radius_sq += 1 + twice_projection
        branch[low, remaining] = mass
    key = radius_sq, remaining
    branch[key] = branch.get(key, 0) + mass
    assert sum(branch.values()) == 1
    return branch


def outcomes(exits_map):
    """Exact mass at x+y*sqrt(D) after squaring the final radius.

    All exits except the first adaptive low have integer radius.
    For that low exit the radicand D is its squared radius.
    The cases below choose D with irrational square root.
    """
    mass = {}
    for (r2, steps), prob in exits_map.items():
        r = round(sqrt(r2))
        for z, p in signs(steps):
            key = ((r + z) ** 2, 0) if r**2 == r2 else (r2 + z**2, 2 * z)
            mass[key] = mass.get(key, 0) + p * prob
    return mass


def difference(first, second):
    return {
        key: value
        for key in first.keys() | second.keys()
        if (value := first.get(key, 0) - second.get(key, 0))
    }


def check_branch(n, depth):
    m = n - 2
    q = depth + 1
    a = Fraction(8 * q, 2**depth)
    assert m >= depth and n % 2 == 0
    num = (1 + a).numerator
    den = (1 + a).denominator
    assert round(sqrt(num)) ** 2 != num or round(sqrt(den)) ** 2 != den
    first, last = Fraction(1, 2), Fraction(1, 2**depth)
    actual = difference(
        outcomes(exits(n, depth, True)), outcomes(exits(n, depth, False))
    )
    predicted = difference(
        outcomes({(1 + a, m - 1): first, ((q - 1) ** 2, m - depth): last}),
        outcomes({(1, m - 1): first, ((q + 1) ** 2, m - depth): last}),
    )
    assert actual == predicted
    assert sum(actual.values()) == 0
    assert sum(x * p for (x, y), p in actual.items()) == 0
    assert sum(y * p for (x, y), p in actual.items()) == 0
    atom = Fraction(comb(m - 1, (m - 2) // 2), 2 ** (m - 1))
    assert actual[2 + a, -2] == first * atom
    assert actual[0, 0] < 0


def constants():
    """Floating point estimates via Euler-Maclaurin tails. No proof uses these."""
    n = 4096
    euler = fsum(1 / j for j in range(1, n + 1)) - log(n) - 1 / (2 * n)
    euler += 1 / (12 * n**2)

    def zeta(p):
        tail = n ** (1 - p) / (p - 1) - 0.5 * n ** (-p)
        tail += (p / 12) * n ** (-p - 1)
        return fsum(j ** (-p) for j in range(1, n + 1)) + tail

    terms = [zeta(k + 1) for k in range(1, 20)]
    lo, hi = 0.375, 0.5
    for _ in range(55):
        s = (lo + hi) / 2
        d = 0.5 - s
        slope = log(2) - euler - fsum(t * d**k for k, t in enumerate(terms, 1))
        if slope < 0:
            lo = s
        else:
            hi = s
    delta = d / 2
    density = 4 ** (s + 0.5) * gamma(s + 0.5) * s / (sqrt(pi) * gamma(1 - s))
    central = density * 2 ** (1 - s) * gamma(2 - s) / 6
    odd = density * sqrt(2 * pi) * (1 + 2 * s) * zeta(1 + 2 * s) / pi ** (1 + 2 * s)
    beta = sqrt(odd / central)
    rate = beta * log(2) / (2 - 2 * s)
    assert 0.375 < s < 0.5 and exp(-rate) < 1
    print(f"s*={s:.10f}, delta={delta:.10f}, J={central:.10f}, K(0)={odd:.10f}")
    print(f"beta*={beta:.10f}, lambda*={rate:.10f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for size, depth in [(20, 6), (26, 7), (38, 12), (64, 21)]:
        check_branch(size, depth)
        print(f"Exact branch checks passed at N={size}, depth={depth}")
    constants()
