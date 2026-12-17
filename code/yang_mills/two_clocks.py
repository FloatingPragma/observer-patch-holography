"""What two separate delay grids hide in a bounded positive-energy detector.

This is a synthetic comparison, not a lattice spectrum. Use h as time unit.
Each term has energy X + i a + j b, with X uniform in [0,b/2].
The exact checks concern all grid writes and the joint sign bound.
The complex values at the chosen pair are numerical illustrations.
"""

import json
from cmath import exp
from fractions import Fraction as F
from math import comb, pi, sin, sqrt


def bands(parity):
    if parity not in (0, 1):
        raise ValueError("Choose even or odd")
    return [
        (i, j, F(comb(2, i) * comb(2, j), 8))
        for i in range(3)
        for j in range(3)
        if (i + j) % 2 == parity
    ]


def folded(parity, clock):
    """At an integer write the energy shift indexed by clock has phase one.

    Retain the other index, total weight and both first moment coefficients.
    The uniform part and its derivative enter with the same total weight.
    """
    if clock not in (0, 1):
        raise ValueError("Choose the first or second receiver")
    result = []
    for k in range(3):
        group = [row for row in bands(parity) if row[1 - clock] == k]
        result.append(
            tuple(sum(p * z[s] for *z, p in group) for s in (0, 1))
            + (sum(p for i, j, p in group),)
        )
    return tuple(result)


def overlap(t, parity):
    a, b = 2 * pi, sqrt(2) * pi
    s = t * b / 4
    base = exp(1j * s) * (sin(s) / s if s else 1)
    return base * sum(
        float(p) * exp(1j * t * (a * i + b * j)) for i, j, p in bands(parity)
    )


def sign_margin():
    """Rational bounds using pi < 22/7 and a bracket on sqrt(2)."""
    l, r = F(141421, 100000), F(141422, 100000)
    pi_max = F(22, 7)
    if not l * l < 2 < r * r or not 1 < l < r < F(3, 2):
        raise ArithmeticError("Invalid radical bracket")
    if not F(485, 1000) < 6 * l - 8 < 6 * r - 8 < F(515, 1000):
        raise ArithmeticError("Delays too far from the halfway point")
    theta = pi_max * (1 - F(5, 4) / r)
    if not (
        0 < 1 - F(5, 4) / l
        and 1 - theta**2 / 2 > F(92, 100)
        and 1 - (pi_max / (4 * l)) ** 2 / 6 > F(89, 100)
    ):
        raise ArithmeticError("Halfway bounds inconclusive")
    if not pi_max * (2 + 5 * r / 4) < 12:
        raise ArithmeticError("Mean bound too small")
    return F(89, 100) * F(3, 4) * F(92, 100) - 12 * F(20, 1000)


def report():
    for parity in (0, 1):
        if sum(p for i, j, p in bands(parity)) != 1:
            raise ArithmeticError("Unnormalized spectral law")
    if any(folded(0, clock) != folded(1, clock) for clock in (0, 1)):
        raise ArithmeticError("Separate grids resolve the alternatives")
    margin = sign_margin()
    if margin <= F(36, 100):
        raise ArithmeticError("Insufficient contrast")
    t = 6 * sqrt(2) - 8

    def value(parity):
        z = overlap(t, parity)
        return [round(z.real, 10), round(z.imag, 10)]

    return {
        "domain": "Synthetic positive-energy detector. Calibrated spacings h and sqrt(2) h. Same preparation accessible at pairs of writes with phase.",
        "individual": "All overlap and first slope samples agree on each separate grid.",
        "thresholds_in_inverse_h": ["0", "sqrt(2) pi"],
        "writes": {"observer_1": 8, "observer_10": 6},
        "delay_in_h": round(t, 12),
        "even_complex": value(0),
        "odd_complex": value(1),
        "absolute_delay_error_in_h": "1/200",
        "signed_real_lower_bound_before_readout_error": str(margin),
        "additional_real_error_preserving_sign": "9/25",
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
