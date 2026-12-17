"""Local clock and area predictions for the compact, sharp Einstein-scalar branch.

No simulated optical measurements. The rational w values in the tests are
algebraic checks of a relation which holds for any positive conformal scale.
"""

from fractions import Fraction as Q

import numpy as np

from .. import panel
from . import constraints

RAY = (Q(3, 5), Q(4, 5), Q(0))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def reading(normal, x, w, ray=RAY, corrected=False):
    """Trace-reversed response in a unit frame at the pole.

    x is the dimensionless source amplitude, including the hypothesized gain.
    The corrected branch multiplies the initial normal momentum by w(pole)^4.
    """
    assert w > 0 and dot(ray, ray) == 1
    t, *space = normal
    z = dot(ray, space)
    d = x / w**4
    return d * (t * t + z * z + 2 * t * z * (1 if corrected else 1 / w**4))


def compare(values, x, ray=RAY):
    """Residuals from only the emitter and the opposite axial pairs."""
    q, *other = values[:7]
    m = tuple(Q(4, 15) * (other[j] - other[j + 1]) for j in range(0, 6, 2))
    return {
        "central": q,
        "momentum": m,
        "independent_gain_residual": q * q - x * dot(ray, m),
        "null_residual": q * q - dot(m, m),
        "axis_residuals": tuple(
            (other[2 * i] + other[2 * i + 1]) * 8 - (25 + 9 * u * u) * q
            for i, u in enumerate(ray)
        ),
    }


def coefficients():
    """Second-order ruler coefficient and first correction to each comparison."""
    w2 = constraints.polynomial(constraints.scalar_terms(1), 0, 1)
    return {
        "scale_quadratic": w2,
        "central_cubic": -4 * w2,
        "momentum_cubic": -8 * w2,
        "null_quartic": 8 * w2,
    }


def recover(values):
    """Invert all ten readings by rational elimination and predict the eleventh."""
    matrix = [
        [n[i] * n[j] * (1 + (i != j)) for i, j in panel.interval.MONOMIALS]
        for n in (cfg.normal for cfg in panel.settings())
    ]
    inverse = panel.interval.inverse(np.array(matrix[:10], dtype=object))
    decoded = tuple(dot(row, values[:10]) for row in inverse)
    return decoded, dot(matrix[-1], decoded)


def rigorous_bound():
    """A posteriori enclosure using the analytic inverse estimates in NONLINEAR."""
    a, b, d = Q(99, 100), Q(101, 100), Q(1, 40)
    assert (
        sum(
            abs(c) * (Q(4, 27) if power == (4, 2) else 1)
            for power, c in constraints.scalar_terms(1).items()
        )
        < d
    )
    gram = Q(7, 48) ** 2 * Q(3, 4) / a**12
    assert gram < Q(135, 1000) ** 2 and Q(4, 3) * gram < Q(16, 100) ** 2
    assert 2 * (2 + Q(2, 3) * b**6 * Q(135, 1000)) < Q(42, 10)
    n = 60 * b**3 * d * d + (Q(2, 3) * Q(16, 100) ** 2 + 16 * Q(2, 5) ** 4) * b**5
    n += 18 * Q(2, 5) ** 2 * 5 * b**4 * d + Q(42, 10) ** 2 / a**7 + 7 * d / a**8 + 4 * d
    assert n / (4 * (1 - Q(315, 1000))) < 8
    # Bound pi by rational endpoints. Enclose the full initial constraints.
    lo, hi = [1 / (189 * pi) ** 2 for pi in [Q(31415927, 10**7), Q(31415926, 10**7)]]
    c = coefficients()["scale_quadratic"]
    w_lo, w_hi = 1 + lo * c - 8 * hi**2, 1 + hi * c + 8 * hi**2
    assert w_lo > 1 and hi < Q(1, 105) ** 2
    return (lo / w_hi**8 * (1 - 1 / w_lo**8), hi / w_lo**8 * (1 - 1 / w_hi**8))


if __name__ == "__main__":
    print(coefficients())
    print("Enclosure of the null residual", tuple(map(float, rigorous_bound())))
