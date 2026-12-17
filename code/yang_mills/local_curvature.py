"""One laboratory's point-square test, in units of one positive lag.

The input moments come from radial and angular momentum integrals on
the conformal branch. No spatially separated entry is used to generate
the Taylor predictor. The comparison with the kernel is independent.
"""

import json
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, isqrt


@cache
def one_component(n, axis):
    """B3 energy or momentum moment after exponential damping and normalization."""
    if type(n) is not int or n < 0 or axis not in ("time", "axial", "transverse"):
        raise ValueError("Use a nonnegative order and a known direction")
    radial = factorial(n + 3) // factorial(3)
    if axis == "time":
        return F(radial)
    if n % 2:
        return F(0)
    # Projection on B3 gives the angular weight 1-u^2 along the third axis.
    # On either other axis its azimuthal average is (1+u^2)/2.
    ang = F(3, (n + 1) * (n + 3))
    return radial * ang * (1 if axis == "axial" else 1 + n // 2)


@cache
def home_moment(n, axis="axial"):
    """Sum the momenta of the two independent field-strength factors."""
    return sum(
        comb(n, i) * one_component(i, axis) * one_component(n - i, axis)
        for i in range(n + 1)
    )


def gram(i, j):
    if min(i, j) < 0:
        raise ValueError("Nonnegative derivative orders required")
    if (i + j) % 2:
        return F(0)
    return (1 if (j - i) % 4 == 0 else -1) * home_moment(i + j)


def upper_sqrt(value):
    scale = 10**18
    return F(1 + isqrt(value.numerator * scale**2 // value.denominator), scale)


def predict(k, half_shift=F(1, 4)):
    if type(k) is not int or k <= 0 or type(half_shift) not in (F, int):
        raise ValueError("Use a positive order and an exact rational distance")
    terms = [F(half_shift) ** j / factorial(j) for j in range(k)]
    predicted = sum(
        (-1) ** i * x * y * gram(i, j)
        for i, x in enumerate(terms)
        for j, y in enumerate(terms)
    )
    remainder2 = gram(k, k) * F(half_shift) ** (2 * k) / factorial(k) ** 2
    r = upper_sqrt(remainder2)
    return {
        "derivative_count": k,
        "home_prediction": predicted,
        "one_vector_error_squared_upper": remainder2,
        "error_upper": 2 * r + r * r,
        "entry_error_multiplier_upper": sum(map(abs, terms)) ** 2,
    }


def cone(scale):
    return home_moment(2, "time") - scale**2 * (
        home_moment(2) + 2 * home_moment(2, "transverse")
    )


def report():
    half = F(1, 4)
    result = predict(32, half)
    # Independent read with the separated magnetic propagator.
    target = (1 + (2 * half) ** 2) ** -4
    if not (
        abs(result["home_prediction"] - target) <= result["error_upper"] < F(12, 10**9)
    ):
        raise ArithmeticError("Failed the square comparison")
    quotient = home_moment(64, "time") / gram(32, 32)
    if not F(1210, 1000) ** 64 < quotient < F(1211, 1000) ** 64:
        raise ArithmeticError("Speed comparison at order 32 failed")
    return {
        "order_32_speed_bound_to_power_64": quotient,
        "domain": "Conformal limit, normalized B3 square. Half-shifts +/-1/4, delay 1.",
        "time_norm_squared": home_moment(2, "time"),
        "axial_norm_squared": home_moment(2),
        "one_transverse_norm_squared": home_moment(2, "transverse"),
        "cone_margin": cone(1),
        "doubled_spatial_label_cone_margin": cone(2),
        "direct": target,
        "doubled_spatial_label_direct": (1 + (4 * half) ** 2) ** -4,
        "home": result,
        "physical_continuum_gap_claim": False,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str))
