"""Compare compact pulse entropy, improved energy and the scalar rim term."""

import json
from math import pi, sqrt
from pathlib import Path

from scipy.integrate import quad

from . import compact_current as pulse

EPOCHS = (0.496, 0.504)
RADII = (1 / 128, 1 / 64, 1 / 32, 1 / 16)
OUT = Path(__file__).with_suffix(".json")


def measure(b, epoch, a):
    """Static areal radius x maps to flat m x at m=epoch/q(x)."""
    edge = sqrt(1 - a * a)
    centre = epoch / edge
    radius = centre * a
    delay = centre - pulse.M0
    if not 0 < centre - radius < centre + radius < 1:
        raise ValueError("outside clock domain")
    word = pulse.clock(radius, b, delay)

    def density(x):
        q = sqrt(1 - x * x)
        m = epoch / q
        rho, tr, rr = pulse.radial(m - pulse.M0, m * x, b)
        normal = m**4 * (rho + 2 * x * tr + x * x * rr) / (q * q)
        return 8 * pi * pi * x * x * (a * a - x * x) / (a * q * (q + edge)) * normal

    bulk = quad(density, 0, a, epsabs=2e-12, epsrel=2e-12)[0]
    w = (pulse.jet(delay + radius, b)[0] - pulse.jet(delay - radius, b)[0]) / (
        2 * radius
    )
    scalar = (centre * w) ** 2
    surface = 4 * pi * a * a * scalar
    wald = -pi * surface / 3
    return dict(
        width=b,
        epoch=epoch,
        areal_radius=a,
        clock_slope=word,
        improved_stress=bulk,
        scalar_square=scalar,
        wald=wald,
        uncorrected=word - bulk,
        corrected=word + wald - bulk,
    )


def report():
    return dict(
        scope="Effective conformal scalar. The clock and stress are independent calculations. The Wald coefficient is a conditional action input.",
        cuts=[measure(b, m, a) for b in pulse.WIDTHS for m in EPOCHS for a in RADII],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
