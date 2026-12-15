"""Enclosed energy from a pair of clock apertures on a prepared scalar pulse."""

import json
from math import atanh, e, exp, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.special import expn

from .current_ball import CAPS, M0
from .field_entropy import entropy_weight
from ..row_28 import guide_current as guide

R = 1 / 40
WIDTHS = (R / 2, R / 4)
OUT = Path(__file__).with_suffix(".json")


def bump(z):
    """Smooth compact profile with unit central height."""
    square = np.square(z)
    return np.exp(1 - 1 / np.maximum(1 - square, 1e-12))


def odd(time, b):
    return time * bump(time / b) / b**2


def jet(t, b):
    """A compact primitive of h and its first two derivatives from one endpoint."""
    v = 1 - (t / b) ** 2
    if v <= 0:
        return 0.0, 0.0, 0.0
    g = exp(1 - 1 / v) / b**2
    return -e * v * expn(2, 1 / v) / 2, t * g, g * (1 - 2 * (1 - v) / v**2)


def radial(t, r, b):
    plus, hp, dp = jet(t + r, b)
    minus, hm, dm = jet(t - r, b)
    w = (plus - minus) / (2 * r)
    wt = (hp - hm) / (2 * r)
    wr = ((hp + hm) / 2 - w) / r
    wtt = (dp - dm) / (2 * r)
    wtr = ((dp + dm) / 2 - wt) / r
    wrr = wtt - 2 * wr / r
    # Covariant tt, tr and rr components in the flat comparison.
    return (
        wt**2 / 2 + wr**2 / 6 - w * wtt / 3,
        (2 * wt * wr - w * wtr) / 3,
        wr**2 / 2 + wt**2 / 6 - w * wrr / 3,
    )


def energy(b):
    """D measures the radial velocity variance on the release section."""

    def moment(k):
        return 2 * pi * quad(lambda r: r**k * odd(r, b) ** 2, 0, b, epsabs=1e-14)[0]

    return moment(0), moment(2)


def clock(radius, b, delay=0.0):
    """C integrates the central variance on the chosen interval."""
    lo, hi = max(-b, delay - radius), min(b, delay + radius)
    if hi <= lo:
        return 0.0
    return (
        pi**2
        / radius
        * quad(
            lambda t: (radius**2 - (t - delay) ** 2) * odd(t, b) ** 2,
            lo,
            hi,
            epsabs=1e-14,
        )[0]
    )


def modal(radius, b, density=16, order=112, high=96):
    """Count the normalized sqrt(x) mode of each disjoint clock band."""
    if not 0 < b < radius:
        raise ValueError("pulse must be inside the aperture")
    z, w = leggauss(order)
    time = (z + 1) * b / 2
    s = 2 * np.arctanh(time / radius)
    step = 1 / density
    left = np.arange(1, high * density) * step
    x = left + step / 2
    norm = x * step
    # Integrate the odd Fourier shift across the band before squaring.
    weights = w * b * odd(time, b) * np.sinc(step * s / (2 * pi))
    shift = step * (np.sin(np.outer(x, s)) @ weights)
    number = shift**2 / norm
    z, w = leggauss(12)
    nodes = x[:, None] + z * step / 2
    mean = ((nodes / np.expm1(2 * pi * nodes)) @ w) / (2 * x)
    limit = 1 + np.ceil(36 / (2 * pi * left))
    return dict(
        bins=len(number),
        max_overflow=int(limit.max()),
        slope=float(entropy_weight(mean, limit) @ number),
        binary=float(entropy_weight(mean, 1) @ number),
    )


def contacts(b, steps, rate=guide.RATE):
    """Tape-derived commutator with a sampled primitive of h. Omit wall effects."""
    kernel = guide.ordered(guide.tapes(4, rate))
    k = np.arange(-4, 5)
    w = -2 * np.sign(k) * kernel[abs(k)].imag
    dt = b / steps
    # Integrate h once at mesh points, then use just the signed contacts.
    axis = np.arange(-steps - 5, steps + 6) * dt
    z, c = leggauss(12)
    times = axis[:-1, None] + (z + 1) * dt / 2
    primitive = np.r_[0.0, np.cumsum((odd(times, b) @ c) * dt / 2)]
    h = np.correlate(primitive, w, mode="valid") / (2 * dt)
    return float(pi * dt * np.dot(h, h))


def caps(b):
    rows = []
    for a in CAPS:
        q = sqrt(1 - a * a)
        centre = M0 / q
        d = centre - M0
        radius = centre * a
        if d + b >= radius:
            raise ValueError("spill across the rim")
        slope = clock(radius, b, d)
        rows.append(dict(a=a, q=q, slope=slope, weighted=a * slope / (2 * pi)))
    i, j, k = rows
    total = (j["weighted"] - i["weighted"]) / (i["q"] - j["q"])
    charge = i["weighted"] + i["q"] * total
    # Only conditional predictions. No measured geometric gain enters.
    moment = (k["weighted"] / k["q"] - i["weighted"] / i["q"]) / (
        1 / k["q"] - 1 / i["q"]
    )
    lo, hi = i["a"], k["a"]
    margin = M0 * (1 - exp(0.2 - atanh(lo))) - b
    time_bound = (atanh(hi) - atanh(lo)) / sqrt(0.75)
    return dict(
        static_energy=charge,
        normal_integral=total,
        slopes=[r["slope"] for r in rows],
        held=2 * pi / k["a"] * (charge - k["q"] * total),
        wrong_flat_intercept=(2 * k["slope"] - i["slope"]) / (3 * pi * i["a"]),
        exterior_forecast=dict(
            clearance=margin,
            max_travel_time=time_bound,
            eta_mean_mu=moment / 4,
            eta_delta_log_ratio=moment
            / 4
            * (1 / (lo * i["q"] ** 2) - 1 / (hi * k["q"] ** 2)),
            eta_inward_corrections=[moment / (4 * u * u) for u in (lo, hi)],
        ),
    )


def two(y1, y2):
    return (2 * y2 - y1) / (3 * pi * R)


def study(b):
    m, i = energy(b)
    y = [clock(j * R, b) for j in (1, 2, 4, 16)]
    cm = [modal(j * R, b) for j in (1, 2)]

    def estimate(name):
        return two(*(z[name] for z in cm))

    return dict(
        width=b,
        energy=m,
        second_moment=i,
        central_slopes=y,
        inferred=two(*y[:2]),
        delayed=two(clock(R, b, R / 4), clock(2 * R, b, R / 4)),
        escaped=two(clock(R, b, 3 * R), clock(2 * R, b, 3 * R)),
        escaped_held=clock(4 * R, b, 3 * R),
        modes=cm,
        counted=estimate("slope"),
        binary=estimate("binary"),
        contacts=[contacts(b, n) for n in (32, 64, 128)],
        frozen=contacts(b, 32, 0),
        caps=caps(b),
    )


def report():
    a, b = map(study, WIDTHS)
    return dict(
        scope="Untagged compact scalar pulse. Effective flat chart, c=hbar=1. Alternate unit de Sitter calibration.",
        radius=R,
        wide=a,
        narrow=b,
        narrow_over_wide={
            k: b[k] / a[k] for k in ("energy", "inferred", "counted", "binary")
        },
        measured_area_loss=None,
        measured_pull=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
