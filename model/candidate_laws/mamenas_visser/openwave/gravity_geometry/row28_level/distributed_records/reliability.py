"""Exact finite reliability for recovering every independently prepared gateway parity."""

from fractions import Fraction
import math


def tail(k, j, p, step):
    """Binomial tail accumulated outwards from its inner endpoint."""
    log_start = (
        math.lgamma(k + 1)
        - math.lgamma(j + 1)
        - math.lgamma(k - j + 1)
        + j * math.log(p)
        + (k - j) * math.log1p(-p)
    )
    term = math.exp(log_start)
    total = term
    while 0 <= j + step <= k:
        if step < 0:
            term *= j * (1 - p) / ((k - j + 1) * p)
        else:
            term *= (k - j) * p / ((j + 1) * (1 - p))
        total += term
        j += step
        if term < total * 1e-16:
            break
    return total


def map_error(k):
    threshold = math.floor(k * math.log2(4 / 3))
    return (tail(k, threshold + 1, 1 / 3, 1) + tail(k, threshold, 1 / 2, -1)) / 2


def binomial_prefix(k, stop, factor):
    total = term = 1
    for j in range(stop):
        term = term * (k - j) * factor // (j + 1)
        total += term
    return total


def exact_error(k):
    # L0/L1 = (4/3)^k / 2^j. Exact integer division fixes the likelihood threshold.
    t = ((4**k) // (3**k)).bit_length() - 1
    p0 = Fraction(binomial_prefix(k, k - t - 1, 2), 3**k)
    p1 = Fraction(binomial_prefix(k, t, 1), 2**k)
    return (p0 + p1) / 2


def bonferroni(edges, e):
    total = term = Fraction(1)
    for j in range(5):
        term = term * e * (edges - j) / (j + 1)
        total += (-1) ** (j + 1) * term
        if j == 3:
            upper = total
    return total, upper


def reliability(edges):
    target = Fraction(99, 100)
    lo, hi = 1, 32768
    # Floating point only locates a pair of neighboring candidate budgets.
    while hi - lo > 1:
        k = (lo + hi) // 2
        if edges * math.log1p(-map_error(k)) >= math.log(0.99):
            hi = k
        else:
            lo = k
    evidence = []
    for k in (lo, hi):
        error = exact_error(k)
        lower, upper = bonferroni(edges, error)
        if k == lo and upper >= target or k == hi and lower < target:
            raise ValueError("Exact reliability bounds do not certify the crossing")
        evidence.append(
            {
                "K": k,
                "optimal_per_interface_error": float(error),
                "all_succeed_probability_bounds": [float(lower), float(upper)],
            }
        )
    return {
        "required_simultaneous_success": float(target),
        "minimum_equal_visits_per_gate": hi,
        "adjacent_exact_rational_bounds_displayed_as_decimals": evidence,
    }
