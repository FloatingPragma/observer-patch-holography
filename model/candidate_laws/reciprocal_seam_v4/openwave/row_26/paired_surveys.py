"""Two weighted comparisons of whole regions. No local radial derivatives as data."""

from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial

from . import moving_shell as shell

TILT = 3 / 8
EPOCH = -0.10
REFERENCE = 0.40
OUT = Path(__file__).with_suffix(".json")


def profile(r, band, slope):
    """A smooth nonnegative sampling weight and its first two derivatives."""
    lo, hi = band
    if hi <= lo or abs(slope) > 1:
        raise ValueError("require ordered rims and a nonnegative tapered window")
    z = (2 * r - lo - hi) / (hi - lo)
    h = Polynomial([1, 0, -1]) ** 2 * Polynomial([1, slope])
    return [h.deriv(i)(z) * (2 / (hi - lo)) ** i for i in range(3)]


def weights(r, w, b, band, slope):
    """Bulk and pole coefficients after transferring the derivative to the survey."""
    B = b * b
    q2 = 1 - r * r
    s2 = 1 + B * w * w
    Q = 1 - r * r * s2
    j = w / (r * q2)
    h = B**2 * w * w * (1 - w * w) / s2
    hw = 2 * B**2 * w * (1 - 2 * w * w - B * w**4) / s2**2
    f, g, u = profile(r, band, slope)
    base = s2 - (1 + B) * r * r + h
    m = base * f + r * h * g / 2
    mr = -2 * r * (1 + B) * f + (base + h / 2) * g + r * h * u / 2
    mw = (2 * B * w + hw) * f + r * hw * g / 2
    d = -np.sqrt(q2 / s2) / (2 * Q**1.5)
    bulk = d * (mr - j * mw + (2 * r * r - 1 / s2) * m / (r * q2))
    return bulk, j * d * m


def stencil(band, slope=0, order=40, b=TILT):
    """Each block holds weights, boosts, centre epochs and aperture radii."""
    r, wr = shell.grid(*band, order)
    w, ww = shell.grid(-1, 1, order)
    x, t = shell.points(r[:, None], w, b, EPOCH)
    coeff = weights(r[:, None], w, b, band, slope)[0]
    records = [
        (-wr * profile(r, band, slope)[1], b, EPOCH, r),
        (-wr[:, None] * ww * coeff, 0, t, x),
    ]
    for pole in (-1, 1):
        x, t = shell.points(r, pole, b, EPOCH)
        boundary = weights(r, pole, b, band, slope)[1]
        records.append((-pole * wr * boundary, 0, t, x))
    return records


def observe(blocks, reading):
    return float(
        sum(
            np.sum(a * (reading(b, t, r) - reading(b, t, np.full_like(r, REFERENCE))))
            for a, b, t, r in blocks
        )
    )


def moments(band, slope=0, order=40, b=TILT):
    # Compute directly in the tilted coordinates. Do not use the shell radii
    # as the release radii.
    r, w, a, _, _ = shell.surfaces(band, b, order=order)
    x, _ = shell.points(r, w, b, 0)
    k = pi * b**2 * r * (1 - w * w) / (np.sqrt(1 - r * r) * (x / r) ** 3 * (1 - x * x))
    m = a * k * profile(r, band, slope)[0]
    return np.array([np.sum(m), np.sum(m * x * x)])


def matched_slope(order=40, b=TILT):
    """Fix the second radius moment ratio to four on blanks alone."""
    near, far = shell.BANDS
    z0, z2 = moments(near, order=order, b=b)

    def gap(s):
        k, j = moments(far, s, order, b)
        return j * z0 - 4 * k * z2

    delta = gap(1) - gap(0)
    slope = float(-gap(0) / delta)
    if abs(slope) >= 1:
        raise ValueError("no positive matching window in this family")
    return slope


def entropy(b, t, r, energy=4.0, offset=0):
    """An arbitrary common interior offset at fixed centre and velocity."""
    return pi * np.hypot(1, b) * (energy / np.sqrt(1 - r * r) - offset)


def compare(i, order=40):
    band = shell.BANDS[i]
    slope = 0 if i == 0 else matched_slope(order)
    k, j = moments(band, slope, order)
    blocks = stencil(band, slope, order)
    budget = sum(float(np.abs(a).sum()) for a, *_ in blocks)
    slow = shell.TILT
    slow_slope = 0 if i == 0 else matched_slope(order, slow)
    slow_k, _ = moments(band, slow_slope, order, slow)
    slow_budget = sum(
        float(np.abs(a).sum()) for a, *_ in stencil(band, slow_slope, order, slow)
    )
    required = observe(blocks, entropy)
    result = dict(
        band=band,
        slope=slope,
        weight=float(k),
        effective_squared_radius=float(j / k),
        unit_mass_survey=required,
        unit_mass_mean_inward=float(required / j),
        paired_balance_error_gain_estimate=float(budget / k),
        slower_control=dict(
            sinh_rapidity=slow, slope=slow_slope, error_gain=float(slow_budget / slow_k)
        ),
    )
    for label, width in zip(("wide", "narrow"), shell.pulse.WIDTHS, strict=True):
        mass, second = shell.pulse.energy(width)

        def pulse(b, t, r):
            mc = 0.5 * np.exp(t)
            offset = ((mc**2 + 0.25) * mass + second) / (2 * mc)
            return entropy(b, t, r, mass / 2, offset)

        result[label] = dict(
            eta_contrast=observe(blocks, pulse),
            eta_mean_inward=float(observe(blocks, pulse) / j),
        )
    return result


def report():
    return dict(
        scope="Conditional field and survey on matched cap families. No observed v4 proper area.",
        moving_shell_sha256=sha256(shell.OUT.read_bytes()).hexdigest(),
        sinh_rapidity=TILT,
        central_epoch=EPOCH,
        subtraction_radius=REFERENCE,
        comparisons=[compare(i) for i in range(2)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=2))
