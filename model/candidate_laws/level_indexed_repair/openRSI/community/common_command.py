"""Complete biased star tables with one Z and one X setting per wing.

Run python3 -IBS common_command.py. Masks S and T name the sites giving a
negative answer to Z and X, respectively. x selects X, a selects minus signs.
Report 0 is H0, reports 1 to n are H_i, n+1 is R, and n+2 means erasure.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod


def subsets(mask):
    s = mask
    while s:
        yield s
        s = (s - 1) & mask
    yield 0


def root(n, p):
    """Strict rational bounds on r_p. At p=0 the root is u_n."""

    def gap(r):
        return r**n - (1 - 2 * p * r) * (1 - r) ** (n - 1)

    lo, hi = F(1, 2), F(2, 3)
    assert gap(lo) < 0 < gap(hi)
    for _ in range(72):
        mid = (lo + hi) / 2
        if gap(mid) > 0:
            hi = mid
        else:
            lo = mid
    assert gap(lo) < 0 < gap(hi)
    return lo, hi


def bounds(lo, hi):
    step = 10**8
    low = int(lo * step)
    assert low < hi * step < low + 1
    return F(low, step), f"(0.{low:08}, 0.{low + 1:08})"


def target(n, t):
    """Compute designated relay probabilities by contraction at each site."""
    p = t * t / (1 + t * t)
    omega = 1 / (1 + n * t)
    assert 0 < t < 1
    # The Gram entries between different rays have these absolute values.
    assert p < t
    assert p * (1 - 2 * p) ** (2 * (n - 1)) < t * t
    assert omega * (1 + n * t) == 1
    # For one normalized relay ray (u,v), the conditional wing vector is
    # proportional to (u,tv). Retain rational coordinates and squared norms.
    rays = {-1: (-t, 1), 0: (1, 0), 1: (t, 1)}
    local = {}
    for k, (u, v) in rays.items():
        norm = (1 + t * t) * (u * u + v * v)
        local[k, False, False] = u * u / norm
        local[k, False, True] = (t * v) ** 2 / norm
        local[k, True, False] = (u + t * v) ** 2 / (2 * norm)
        local[k, True, True] = (u - t * v) ** 2 / (2 * norm)
    bits = [1 << i for i in range(n)]
    law = {}
    outer = {}
    for x, a in product(range(1 << n), repeat=2):
        outer[x, a] = prod(F(1, 2) if x & b else (p if a & b else 1 - p) for b in bits)
        residual = outer[x, a]
        for label in range(n + 1):
            mass = omega
            for i, b in enumerate(bits, 1):
                k = -1 if label == 0 else int(i != label)
                mass *= local[k, bool(x & b), bool(a & b)]
            law[label, x, a] = mass
            residual -= mass
        assert residual >= 0
        law[n + 1, x, a] = residual
    return p, omega * (1 - p) ** n, law, outer


def shared(n, p, gamma, law):
    """Shared weights matching the designated reports and the residual."""
    full = (1 << n) - 1
    mu = {}
    for s in subsets(full):
        mu[0, s, full] = gamma * p**n
    for i in range(n):
        bit = 1 << i
        for s, t in product(subsets(full ^ bit), [0, bit]):
            mu[i + 1, s, t] = gamma * p ** (n - 1) / 2
    # Supersets are visited first. 'taken' sums their allocations.
    taken = defaultdict(F)
    for u in subsets(full):
        x = full ^ u
        for v in subsets(x):
            c = law[n + 1, x, u | v] - taken[u, v]
            assert c >= 0
            t = u | v if x else 0
            mu[n + 1, u, t] = c
            for smaller in subsets(u):
                if smaller != u:
                    taken[smaller, t & ~smaller] += c
    assert sum(mu.values()) == 1
    return mu


def replay(n, weights, expected):
    """Compare every sign and setting string. Include zero-probability cells."""
    cells = defaultdict(F)
    assert all(w >= 0 for w in weights.values())
    for (label, s, t), w in weights.items():
        for x in range(1 << n):
            cells[label, x, (s & ~x) | (t & x)] += w
    assert cells.keys() <= expected.keys()
    assert all(cells[key] == w for key, w in expected.items())


def check(n, t):
    p, gamma, law, outer = target(n, t)
    mu = shared(n, p, gamma, law)
    replay(n, mu, law)
    full = (1 << n) - 1
    required = defaultdict(F)
    for (_, s, v), w in mu.items():
        required[s, v] += w
    lo, hi = root(n, p)
    eta, interval = bounds(lo**n / gamma, hi**n / gamma)
    assert 0 < eta < lo**n / gamma < hi**n / gamma < 1

    def capacity(s, v, lower, upper):
        # B and G increase in r. E0 and E1 decrease.
        return (
            (p * lower) ** (s & v).bit_count()
            * (p * (1 - upper)) ** (s & ~v).bit_count()
            * (F(1, 2) - p * upper) ** (v & ~s).bit_count()
            * (F(1, 2) - p * (1 - lower)) ** (full ^ (s | v)).bit_count()
        )

    # At the algebraic optimum C, B^n uses exactly (p r)^n. At each
    # E1 E0 ... E0 the supply is p^(n-1) r^n / 2 by the root equation.
    # All other comparisons are strict and checked by enclosing intervals.
    saturated = 0
    weights = {key: eta * w for key, w in mu.items()}
    for s, v in product(range(full + 1), repeat=2):
        demand = required[s, v]
        if s == v == full:
            assert demand == gamma * p**n
            saturated += 1
        elif v.bit_count() == 1 and s == full ^ v:
            assert demand == gamma * p ** (n - 1) / 2
            saturated += 1
        else:
            assert demand * hi**n / gamma < capacity(s, v, lo, hi)
        # A second construction at a rational eta strictly below C.
        weights[n + 2, s, v] = capacity(s, v, lo, lo) - eta * demand
    assert saturated == n + 1
    expected = {key: eta * w for key, w in law.items()}
    for (x, a), w in outer.items():
        expected[n + 2, x, a] = (1 - eta) * w
    replay(n, weights, expected)
    print(f"n={n} t={t} C in {interval}  replay eta={eta} cells={len(expected)}")


def main():
    for n, denominator in [
        (2, 10),
        (2, 32),
        (2, 10**8),
        (3, 10),
        (3, 1000),
        (3, 10**8),
        (4, 128),
        (5, 200),
    ]:
        check(n, F(1, denominator))
    for n in range(2, 8):
        lo, hi = root(n, F(0))
        _, interval = bounds(lo**n, hi**n)
        print(f"n={n} limit in {interval}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    main()
