"""Can a single retiming reproduce both the aperture entropy and the endpoint correlations?"""

from functools import cache
import json
from math import pi
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import logsumexp

from . import six_marks as m

s = m.s
p = s.p
OUT = Path(__file__).with_suffix(".json")
DENSITY = 8
HIGH = 960


@cache
def nodes(order):
    return leggauss(order)


@cache
def bands(density, high):
    # Thermal mean of each normalized sqrt(x) mode. Stay in log units for cold bins.
    left = np.arange(1, density * high) / density
    step = 1 / density
    x = left + step / 2
    cap = 1 + np.ceil(36 / (2 * pi * left))
    y, w = nodes(12)
    z = x[:, None] + step * y / 2
    logn = logsumexp(
        np.log(z) - 2 * pi * z - np.log(-np.expm1(-2 * pi * z)), b=w, axis=1
    ) - np.log(2 * x)
    beta = np.logaddexp(0.0, -logn)
    weight = beta.copy()
    warm = beta < 50
    weight[warm] = p.entropy_weight(np.exp(logn[warm]), cap[warm])
    return x, weight


def count(a, b, width, offset=0.0, order=144, density=DENSITY, high=HIGH):
    """A finite number word. Phase reference m=1/2 even when the source shifts."""
    x, weighted = bands(density, high)
    z, w = nodes(order)
    time = 0.5 + offset + width * z
    phase = np.log((time - a) / (b - time)) - np.log((0.5 - a) / (b - 0.5))
    vec = w * z * p.bump(z) * np.sinc(phase / (2 * pi * density))
    amp = np.exp(1j * np.outer(x, phase)) @ vec
    return float(weighted @ (abs(amp) ** 2 / (density * x)) / (2 * pi))


def words(width, **kw):
    return np.array([[count(a, b, width, **kw) for b in m.B] for a in m.A])


def rectangle(y):
    return y[0, 0] + y[2, 2] - y[0, 2] - y[2, 0]


def clock(a, b, delta, derivative):
    return (delta(b) - delta(a)) / (b - a) - (derivative(a) + derivative(b)) / 2


def retimed(width):
    mass, second = p.energy(width)

    # Marks on the two sides of the pulse. The left projective frame is fixed.
    def delta(x):
        return -12 * pi * (mass * (x - 0.5) ** 2 + second) if x > 0.5 else 0

    def derivative(x):
        return -24 * pi * mass * (x - 0.5) if x > 0.5 else 0

    return np.array([[clock(a, b, delta, derivative) for b in m.B] for a in m.A])


def guide_endpoints(width):
    ticks = np.rint((s.MARKS - s.ORIGIN) * s.BASE).astype(int)
    idx, weights = s.shape(width, s.BASE)
    empty, v = s.launch(idx, weights, ticks, s.blank())
    pair = np.outer(v[:3], v[3:])
    blank = s.gram(ticks[:3], ticks[3:], s.blank()).real * s.BASE**2 / (4 * pi)
    # Shared minus independently drawn sign, from independent taps.
    drive = s.read(s.BASE, empty, (1 + pair) / 2)
    assert np.max(abs(v)) < 2e-12
    # Full response also includes one-pair changes, bounded by parity.
    k = s.BASE**4
    d = 1 / empty - 1
    bound = 4 * d * s.BASE**2 / (pi * k * abs(blank))
    return drive / blank, bound


def corrected(y, log_response, charge=1.0):
    """Remove a common chiral vacuum retiming from normalized aperture responses."""
    return y + charge * log_response / (24 * pi)


def bracket(width, y):
    lower = -8 * rectangle(y)
    return [float(lower), float(lower / (1 - 64 * width**2 / 3))]


def report():
    arms = []
    for width in p.WIDTHS:
        change = retimed(width)
        y = words(width)
        between, bound = guide_endpoints(width)
        cross_bound = bound[0, 0] + bound[0, 2] + bound[2, 0] + bound[2, 2]
        predicted = -2 * rectangle(change)
        arms.append(
            dict(
                width=width,
                finite_count=m.summarize(y),
                limiting_entropy_cross=rectangle(change) / 6,
                limiting_central_energy_interval=bracket(width, change / (12 * pi)),
                finite_word_estimate=-8 * rectangle(y),
                retimed_log_cross=predicted,
                counts_log_cross=-24 * pi * rectangle(y),
                between_pairs_log_cross=float(rectangle(between)),
                within_pair_cross_bound=float(cross_bound),
                absolute_energy_leak_bound=float(
                    abs(m.MATRIX[1]) @ bound.ravel() / (24 * pi)
                ),
                max_guide_endpoint_mean_below=2e-12,
                min_discrepancy_at_one_pair=abs(predicted) / 4,
            )
        )
    return dict(
        scope="One common central clock on a chiral vacuum. Finite counts assume field modes.",
        central_charge=1,
        density=DENSITY,
        high=HIGH,
        pairs_for_bound=s.BASE**4,
        bands=DENSITY * HIGH - 1,
        arms=arms,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
