"""Alternating tie visits. Amplitudes per two-site cell in increasing tag order."""

from fractions import Fraction as F
from functools import lru_cache
from math import prod, sqrt, factorial
import json


def phases(n, t=0.5):
    """Cell Bloch multiplier, even-layer translation coefficient and period phase."""
    h = -n / 2 + 1j * t
    mu = h / (h + n)
    nu = (h - 1j) / (h + n - 1j)
    return mu * nu, mu, mu / nu


@lru_cache(maxsize=128)
def factors(n, t):
    """u_j, v_j, R and norm of the pole-free formula for one cell."""
    h = -n / 2 + 1j * t
    u = tuple((h + j) / (h + n) for j in range(n + 1))
    v = tuple((h + j - 1j) / (h + n - 1j) for j in range(n + 1))
    r = (h + n - 1j) / (h + n)
    b = abs(h + n - 1j) ** 2
    norm2 = (1 + abs(r) ** 2) * prod(b / (j * (n - j)) for j in range(1, n))
    return u, v, r, sqrt(norm2)


def amplitude(xs, t=0.5):
    """Normalized per cell x1 in {0,1}, including singular limits at t=0,1."""
    n = len(xs)
    if not n or any(b <= a for a, b in zip(xs, xs[1:])):
        raise ValueError("Use a nonempty tuple of strictly increasing sites")
    u, v, r, norm = factors(n, t)
    cell, p = divmod(xs[0], 2)
    value = (u[0] * v[0]) ** cell * v[0] ** p * r ** sum(x % 2 for x in xs) / norm
    for j, (a, b) in enumerate(zip(xs, xs[1:]), start=1):
        pairs, left = divmod(b - a - 1, 2)
        value *= (u[j] * v[j]) ** pairs
        if left:
            value *= u[j] if a % 2 == 0 else v[j]
    return value


def compactness(n, total, pair):
    """All gaps closed, mean inclusive span, geometric tails for vacancy pairs.

    Arguments total and pair are A+B and AB. For real t use
    A=N²/4+t² and B=N²/4+(t−1)².
    """
    d = [j * (n - j) for j in range(1, n)]
    width = 1 + sum(2 * pair / (total * x) for x in d)
    compact = factorial(n - 1) ** 2 / pair ** ((n - 1) // 2)
    if n % 2 == 0:
        compact *= 2 / total
    tails = [1 - x * (total - x) / pair for x in d]
    return compact, width, tails


def examples(n):
    """Exact observable predictions for the stationary and fastest modes."""
    k = F(n * n + 1)
    out = {}
    for name, total, pair in (
        ("stationary", k / 2, (k / 4) ** 2),
        ("fastest", k, k * n * n / 4),
    ):
        compact, width, tails = compactness(n, total, pair)
        out[name] = dict(
            contiguous=str(compact),
            mean_span=str(width),
            gap_pair_ratios=list(map(str, tails)),
        )
    return out


if __name__ == "__main__":
    print(json.dumps({n: examples(n) for n in (2, 3, 9)}, indent=2))
