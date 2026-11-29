"""Rational elementary upper bounds for the joint confidence-region tails."""

from fractions import Fraction as F
from math import isqrt


def atan_bounds(q, terms):
    value = sum((-1) ** j * q ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
    next_term = (-1) ** terms * q ** (2 * terms + 1) / (2 * terms + 1)
    return min(value, value + next_term), max(value, value + next_term)


def pi_bounds():
    a, b = atan_bounds(F(1, 5), 50)
    c, d = atan_bounds(F(1, 239), 16)
    return 16 * a - 4 * d, 16 * b - 4 * c


def exp_negative_upper(x):
    term = F(1)
    total = term
    for j in range(1, 161):
        term *= -x / j
        total += term
    # After the160th term the decreasing alternating remainder is negative.
    assert x < 161 and total > 0
    return total


def sqrt_lower(x):
    scale = 10**50
    n = isqrt((x.numerator * scale**2) // x.denominator)
    value = F(n, scale)
    assert value**2 <= x
    return value


def density_upper(a):
    pi_low, _ = pi_bounds()
    return exp_negative_upper(a * a / 2) / sqrt_lower(2 * pi_low)


def normal_tail_upper(a):
    # I3>0 in the recurrence Ik+1=k Ik-1-a Ik gives the strict Mills upper bound.
    return density_upper(a) * (a * a + 2) / (a**3 + 3 * a)


def certified_coverage():
    # For13 degrees of freedom, use the exact half-integer gamma recurrence.
    odd = 1
    series = F(0)
    for j in range(6):
        if j:
            odd *= 2 * j + 1
        series += F(25**j, odd)
    bao_tail = density_upper(F(5)) * (F(27, 70) + 10 * series)
    age_tail = 6 * normal_tail_upper(F(53, 20))
    coverage = 1 - bao_tail - age_tail
    assert coverage > F(95, 100)
    return coverage, bao_tail, age_tail


if __name__ == "__main__":
    coverage, bao, age = certified_coverage()
    print("Certified joint coverage lower bound:", float(coverage))
    print("BAO tail upper:", float(bao), "three age tails upper:", float(age))
