"""Three local echo windows. Conditional optical forecasts, no measured rim trajectories."""

import json
from math import acosh, cosh, log, sinh, sqrt, tanh
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from . import compact_current, rim_threshold, six_marks

OUT = Path(__file__).with_suffix(".json")
INNER, OUTER = rim_threshold.U, rim_threshold.V
MIDDLE = 3 / 8
ZMAX = 0.08


def y(r):
    return 1 / sqrt(1 - r * r)


def lowest(r, z):
    return sqrt(1 - (cosh(z) / y(r)) ** 2)


def probabilities(r, z):
    return (np.sinh(z * np.arange(1, 4)) / (r * y(r))) ** 2


def polynomial(p):
    a, b, c = p
    return (b - a) ** 2 - a * c


def gradient(p):
    a, b, c = p
    return np.array([2 * (a - b) - c, 2 * (b - a), -a])


def forecast(r, z):
    """Probability change per unit T, at one half-return deadline 2qz."""
    if not 0 < z <= ZMAX or not INNER <= lowest(r, z) <= r <= OUTER:
        raise ValueError("chord must fit the stationary band and blank window")

    def price(lag):
        radius = sqrt(1 - (cosh(z) / (y(r) * cosh(lag))) ** 2)
        fraction = (tanh(lag) / radius) ** 2
        return (1 + fraction) * rim_threshold.price(radius) - rim_threshold.price(r)

    return -sinh(2 * z) / (r * y(r)) ** 2 * quad(price, 0, z, epsabs=1e-14)[0]


def profile(z, dilation):
    """Change of log probability for a radial optical dilation at Y(local)/Y(home)."""
    return (
        -2
        * quad(lambda u: dilation(cosh(u) / cosh(z)), 0, z, epsabs=1e-14)[0]
        / tanh(z)
    )


def contrast(r, z):
    p = probabilities(r, z)
    dp = np.array([forecast(r, j * z) for j in (1, 2, 3)])
    g = gradient(p)
    norm = p[0] * p[2]
    slope = g @ dp
    # Three ordered stop bits from a single trial, miss included.
    cov = np.minimum.outer(p, p) - np.outer(p, p)
    return dict(
        rim=r,
        z=z,
        half_deadline=2 * z / y(r),
        minimum_radius=lowest(r, 3 * z),
        blank=p.tolist(),
        probability_slope=dp.tolist(),
        combination_slope=slope,
        normalized_slope=slope / norm,
        blank_linear_sd=sqrt(g @ cov @ g) / norm,
        gain_from_rate_slopes=sum(abs(g)) / norm,
    )


def cover(k):
    """Equal log-Y cells with overlapping chords by an interior limit."""
    ratio = (y(OUTER) / y(INNER)) ** (1 / k)
    homes = [sqrt(1 - (y(INNER) * ratio**i) ** -2) for i in range(1, k)] + [OUTER]
    return homes, acosh(ratio)


def sources():
    rows = []
    for width in compact_current.WIDTHS:
        # Same centrally measured pulse as the sign and aperture experiments.
        apertures = six_marks.from_launch(10240, width, 0)
        estimates, _ = six_marks.infer(apertures)
        rows.append(
            dict(
                width=width,
                eta_T_sign=estimates[1] / 4,
                eta_T_limit=compact_current.energy(width)[0] / 8,
            )
        )
    return rows


def report():
    homes, bound = cover(35)
    src = sources()
    first = contrast(MIDDLE, ZMAX / 3)
    return dict(
        scope="Prepared central signs plus conditional stationary optical forecasts.",
        single=first,
        checks=[contrast(r, z) for r in (MIDDLE, OUTER) for z in (0.01, 0.02)],
        eta_scaled=[s["eta_T_limit"] * first["normalized_slope"] for s in src],
        sources=src,
        cover=dict(
            homes=homes,
            maximum_round_trip=4 * bound,
            log_y_span=log(y(OUTER) / y(INNER)),
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), allow_nan=False, indent=2) + "\n")
