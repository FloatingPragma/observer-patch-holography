"""Two apertures seen in a moving frame and the mean response of free probes.

The arbitrary radial and clock profiles below are derivatives of comparison
metrics. A change of the observer speed is finite, the source derivative is at
zero drive. No Einstein equation or time independence is used.
"""

import json
from hashlib import sha256
from math import hypot, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from . import compact_current as pulse

OUT = Path(__file__).with_suffix(".json")
BANDS = ((0.20, 0.24), (0.40, 0.48))
TILT = 0.2  # rapidity parameter sinh(rapidity)
ORDER = 32


def grid(lo, hi, order):
    z, w = leggauss(order)
    return lo + (hi - lo) * (z + 1) / 2, (hi - lo) * w / 2


def points(r, w, b, tau):
    """Static readings (areal radius, time) along a tilted shell in the blank."""
    q = np.sqrt(1 - r * r)
    s = np.sqrt(1 + (b * w) ** 2)
    x = r * s
    t = tau + np.arctanh(b * r * w / q)
    return x, t


def surfaces(band, b, tau=0, order=ORDER):
    u, v = band
    if not (0 < u < v < 1 / hypot(1, b)):
        raise ValueError("moving shell must stay in the open static patch")
    r, wr = grid(u, v, order)
    w, ww = grid(-1, 1, order)
    return (
        r[:, None],
        w,
        wr[:, None] * ww,
        np.array([[u], [v]]),
        np.array([[-1.0], [1.0]]) * ww,
    )


def measured(band, b, radial, lapse, tau=0, order=ORDER):
    """Difference V_b(v)−V_b(u) from proper shell volume and two rim surveys.

    radial(t,x) is p = δ log √F. lapse(t,x) is n = δ log N.
    Use the Jacobian of the tilted slice directly for the two surveys.
    """
    r, w, weight, rims, sign = surfaces(band, b, tau, order)

    def trace(a):
        x, t = points(a, w, b, tau)
        q = np.sqrt(1 - a * a)
        f = 1 - x * x
        tr = b * w / (q * f)
        tw = b * a * q / f
        xr = x / a
        xw = a * a * b * b * w / x
        p = radial(t, x)
        n = lapse(t, x)
        length = -q * q * (n * f * tr**2 + p * xr**2 / f)
        rim = -(1 - w * w) / a**2 * (n * f * tw**2 + p * xw**2 / f)
        return length, rim

    radial_part, angular = trace(r)
    volume = (
        2 * pi * np.sum(weight * r * r / np.sqrt(1 - r * r) * (radial_part + angular))
    )
    area = 2 * pi * rims**2 * trace(rims)[1]
    correction = np.sum(sign * rims * area / (2 * np.sqrt(1 - rims * rims)))
    return float(volume - correction)


def weighted(band, b, observable, tau=0, order=ORDER):
    """Unnormalized positive integral of an observation over the tilted annulus."""
    r, w, weights, _, _ = surfaces(band, b, tau, order)
    x, t = points(r, w, b, tau)
    k = pi * b * b * r * (1 - w * w) / (np.sqrt(1 - r * r) * (x / r) ** 3 * (1 - x * x))
    return float(np.sum(weights * k * observable(t, x)))


def correction(band, b, radial, tau=0, order=ORDER):
    """One signed combination of radial lengths. No observed clock gradient."""

    def zero(t, x):
        return 0

    survey = measured(band, b, radial, zero, tau, order)
    conversion = weighted(band, b, lambda t, x: 2 * x**3 * radial(t, x), tau, order)
    return survey + conversion


def mean(band, b, survey, radial, tau=0, order=ORDER):
    if b == 0:
        raise ValueError("rest apertures leave the lapse undetermined")
    norm = weighted(band, b, lambda t, x: 1, tau, order)
    return (survey - correction(band, b, radial, tau, order)) / norm


def prediction(band, b, energy):
    u, v = band
    return pi * hypot(1, b) * energy * (1 / sqrt(1 - v * v) - 1 / sqrt(1 - u * u))


def comparison(band, b):
    # Test the instrument on unit amplitude. Both metrics have the same p.
    def radial(t, x):
        return -1 / (x * (1 - x * x))

    def other(t, x):
        return radial(t, x) + 2 / x

    scale = weighted(band, b, lambda t, x: 1)
    good = measured(band, b, radial, radial)
    bad = measured(band, b, radial, other)
    rest = measured(band, 0, radial, radial)
    changes = []
    for width in pulse.WIDTHS:
        energy = pulse.M0 * pulse.energy(width)[0]
        changes.append(
            dict(
                width=width,
                energy=energy,
                required_eta_moving_difference=prediction(band, b, energy),
                required_eta_mean=energy / 4,
            )
        )
    return dict(
        rims=band,
        normalization=scale,
        rest_difference=rest,
        rest_alternative=measured(band, 0, radial, other),
        moving_difference=good,
        moving_alternative=bad,
        corrected_mean=mean(band, b, good, radial),
        alternative_mean=mean(band, b, bad, radial),
        effective_radius=sqrt(weighted(band, b, lambda t, x: x * x) / scale),
        independent_difference_error_gain=1 / scale,
        conditional_predictions=changes,
    )


def report():
    return dict(
        scope="First variation of comparison geometries, no measured v4 proper area or coupling.",
        compact_current_sha256=sha256(pulse.OUT.read_bytes()).hexdigest(),
        sinh_rapidity=TILT,
        physical_speed=TILT / hypot(1, TILT),
        unit_amplitude_controls=[comparison(band, TILT) for band in BANDS],
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=2))
