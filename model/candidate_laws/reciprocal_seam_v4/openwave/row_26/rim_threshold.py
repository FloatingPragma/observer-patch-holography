"""Blank-chord predictions for threshold bits on a stationary spherical band."""

import json
from math import atanh, cosh, sinh, sqrt, tanh
from pathlib import Path

from scipy.integrate import quad

from . import compact_current

OUT = Path(__file__).with_suffix(".json")
U, V = 0.25, 0.5
SETTINGS = ((0.3, 0.09), (0.45, 0.09))


def price(r):
    return 1 / (r * (1 - r**2))


def lapse_only(r):
    """m=0 and D=3-1/h. This reproduces the unit target's fourth coefficient."""
    return -2 / r - r / (2 * (1 - r**2)) + 1.5 * atanh(r)


def response(home, span, mass, lapse):
    """CDF slope at a fixed half-return proper threshold q(home) * span."""
    q = sqrt(1 - home**2)
    if not (U < home <= V and 0 < span <= 0.1 and q * cosh(span / 2) < sqrt(1 - U**2)):
        raise ValueError("use a short direct chord strictly inside the inner cut")

    def change(z):
        r = sqrt(1 - (q * cosh(span / 2) / cosh(z)) ** 2)
        radial = (tanh(z) / r) ** 2
        return lapse(home) - lapse(r) + radial * mass(r) * price(r)

    scale = (q / home) ** 2
    delay = 2 * q * quad(change, 0, span / 2, epsabs=1e-15)[0]
    return -sinh(span) * scale * delay / (2 * q)


def target(home, span):
    return response(home, span, lambda _: 1, lambda r: -price(r))


def report():
    settings = []
    for home, span in SETTINGS:
        q = sqrt(1 - home**2)
        exact = target(home, span)
        shifted = response(home, span, lambda _: 0, lapse_only)
        settings.append(
            dict(
                home=home,
                threshold=q * span,
                blank=(q * sinh(span / 2) / home) ** 2,
                per_unit=exact,
                fourth_only=shifted,
                difference=shifted - exact,
                eta_slopes=[
                    compact_current.energy(b)[0] * exact / 8
                    for b in compact_current.WIDTHS
                ],
            )
        )
    # Deliberate fit of one ordinary pooled rate, without using the second moment.
    fit = sum(row["per_unit"] for row in settings) / sum(
        row["fourth_only"] for row in settings
    )
    errors = [fit * row["fourth_only"] - row["per_unit"] for row in settings]
    return dict(
        scope="Conditional response per unit inward coefficient. No observed light or gravity.",
        settings=settings,
        fitted_mean_gain=fit,
        mean_residual=sum(errors) / 2,
        rms_residual=sqrt(sum(e**2 for e in errors) / 2),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
