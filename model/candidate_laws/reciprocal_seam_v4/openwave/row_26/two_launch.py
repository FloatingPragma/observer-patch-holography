"""Two endpoint contrasts. Conditional metrics and exact sign checks only."""

import json
import numpy as np
from math import sqrt
from pathlib import Path

from flint import arb, ctx
from scipy.integrate import quad

OUT = Path(__file__).with_suffix(".json")
U, W, V = 0.25, 0.375, 0.5
BANDS = ((U, W), (W, V))
DEN = (135, 60)  # inverse squared impacts at launch sine 1/3 and 1/2


def c(r):
    return 1 / (r * (1 - r * r))


def certificate(left, right):
    """Enclose primitive differences and compare at the worst endpoints."""
    with ctx.workprec(160):
        x, y = arb(left), arb(right)
        z1, z2 = [1 / arb(d) for d in DEN]

        def cosine(r, z):
            return (1 - z * (1 / r**2 - 1)).sqrt()

        def primitives(r, z):
            a = cosine(r, z)
            return -1 / ((1 + z) * r * a), -((1 + z) / a + a) / z

        def integrate(z):
            p, t = primitives(x, z)
            q, u = primitives(y, z)
            return q - p, u - t

        p1, t1 = integrate(z1)
        p2, t2 = integrate(z2)
        k = (2 * p2 + t2) / (2 * p1 + t1)
        bound = c(x) / 9
        low = (cosine(x, z1) / cosine(x, z2)) ** 3
        high = (cosine(y, z1) / cosine(y, z2)) ** 3 * (
            (bound + z2 / y**3) / (bound + z1 / y**3)
        )
        norm = (2 + c(arb(U))) * (k * p1 - p2)
        gain = (k / z1.sqrt() + 1 / z2.sqrt()) / norm
        assert low < k < high and norm > 0 and bound < 2
        assert gain < (14 if left == U else 77)
        return dict(
            lower=float(low),
            K=float(k),
            upper=float(high),
            norm=float(norm),
            error_gain=float(gain),
        )


def estimate(shifts, panel):
    x, y = [z * sqrt(d) for z, d in zip(shifts, DEN, strict=True)]
    return (panel["K"] * x - y) / panel["norm"]


def weight(r, d):
    return 1 / (r**2 * (1 - (1 / r**2 - 1) / d) ** 1.5)


def shifts(left, right, residual):
    """Azimuth derivative for T=1 and additional response (mu,h)."""

    def integrand(r, d):
        mu, h = residual(r)
        return weight(r, d) * (c(U) + h - (1 + mu) / (d * r**3)) / sqrt(d)

    return [quad(integrand, left, right, args=(d,))[0] for d in DEN]


def mimic(r, mix):
    x = max((W - r) / (W - U), 0)
    return -(x**4), -c(U) * (mix * x**4 + (1 - mix) * x**64)


def compare(middle, outer, error=0.0):
    """Use derivatives of cumulative landing azimuth, at launch sines 1/3,1/2.

    Error is per cumulative derivative. It needs to include statistical
    and differencing allowances. Assumes the calibrated weights are exact.
    The interval concerns the middle combination, not a point acceleration.
    """
    readings = np.asarray([middle, outer], dtype=float)
    if readings.shape != (2, 2) or not np.all(np.isfinite(readings)):
        raise ValueError("need four finite landing derivatives")
    if not np.isfinite(error) or error < 0:
        raise ValueError("nonnegative finite error required")
    first, second = (certificate(a, b) for a, b in BANDS)
    inner = estimate(readings[0], first)
    last = estimate(readings[1] - readings[0], second)
    # Strictly rounded up from the verified norm bounds. The outer segment
    # uses a difference, so the absolute-error allowance is doubled.
    return dict(
        inner=float(inner),
        outer=float(last),
        middle_lower=float(inner - 14 * error),
        middle_upper=float(last + 154 * error),
    )


def report():
    def zero(r):
        return 0, 0

    target = [shifts(a, b, zero) for a, b in BANDS]

    def miss(t):
        return shifts(U, W, lambda r: mimic(r, t))[1] - target[0][1]

    mix = miss(0) / (miss(0) - miss(1))
    panels = [certificate(a, b) for a, b in BANDS]
    alt = [shifts(a, b, lambda r: mimic(r, mix)) for a, b in BANDS]
    return dict(
        domain="conditional static bands, T=1, no measured optical transfer",
        bands=BANDS,
        launch_sines=["1/3", "1/2"],
        panels=panels,
        target_delta_phi=target,
        mimic_mix=mix,
        mimic_delta_phi=alt,
        mimic_estimates=[estimate(s, p) for s, p in zip(alt, panels, strict=True)],
        held_log_spacing=[c(U) - c(r) for r in (W, V)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
