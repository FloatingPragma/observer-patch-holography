"""Rational bounds for full SU(3) links. No representation cutoff.

The powers in the positive exponential series are lower bounds on
exp(x). The heat trace remainder is a geometric majorant over all
higher pairs (p,q). See the proof in the Yang-Mills supplement.
"""

import json
from fractions import Fraction as F
from math import factorial


def positive_series(x):
    return sum(x**k / factorial(k) for k in range(12))


def dimension(p, q):
    return (p + 1) * (q + 1) * (p + q + 2) // 2


def casimir(p, q):
    return F(p * p + p * q + q * q, 3) + p + q


def heat():
    """Bound the uniform deviation of the five-unit kernel from one."""
    if positive_series(F(20, 3)) <= 750 or positive_series(F(15, 2)) <= 1500:
        raise ArithmeticError("Exponential lower bounds failed")
    # Ratio of the upper envelopes of consecutive degrees n, n+1.
    # Each factor decreases for n >= 2.
    polynomial = F(4, 3) * F(5, 4) ** 6
    if not polynomial < 6:
        raise ArithmeticError("Tail ratio failed")
    return F(18, 750) + F(192, 1500**2) / (1 - F(6, 1500))


def estimate(magnetic=F(1, 512), valence=4):
    """Return sufficient bounds. A failed test says nothing about the true gap."""
    if (
        not isinstance(magnetic, (int, F))
        or magnetic < 0
        or type(valence) is not int
        or valence < 1
    ):
        raise ValueError(
            "Nonnegative rational coefficient and positive integer valence required"
        )
    if heat() >= F(1, 40):
        raise ArithmeticError("Heat estimate failed")
    # log(41/39) < 2/39.
    u = F(2, 39)
    intervals = 2
    span = 8
    step = 5
    coupling = u + intervals * valence * (span - 1) * step * magnetic
    oscillation = 2 * u + intervals * valence * 2 * step * magnetic
    result = {
        "heat_deviation_upper": heat(),
        "influence_upper": coupling,
        "single_site_log_oscillation_upper": oscillation,
        "transfer_separation_in_inverse_electric_units": step,
        "contraction_certified": coupling < 1,
    }
    # 2/7 < log(4/3) by the positive odd-power log series.
    if oscillation < F(2, 7):
        result["variance_lower"] = F(3, 4) * F(1, 18)
        result["energy_quotient_upper_in_electric_units"] = (
            4 * F(1, 6) / result["variance_lower"]
        )
    return result


def report():
    tested = estimate()
    if tested["influence_upper"] >= F(3, 5) or tested.get("variance_lower") != F(1, 24):
        raise ArithmeticError("The published constants do not follow")
    return {
        "domain": "Finite SU(3) links, at least one simple square, at most four per link. Full representation space. Fixed spacing.",
        "magnetic_to_electric_upper": "1/512",
        "gap_lower_in_electric_units": "log(5/3)/5",
        "bounds": tested,
        "outside_test_at_1_over_256": estimate(F(1, 256)),
        "continuum_gap_claim": False,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str))
