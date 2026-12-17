"""Check the transition readings without fitting a trajectory.

The uniform estimate uses a low band on the infinite planar lattice,
with compensated oscillator measure on each leg. The independent numerical
example integrates individual planar modes with their actual rotation.
"""

import json
from fractions import Fraction as Q
from math import factorial, sqrt

import numpy as np
from scipy.special import roots_legendre

from . import plane_source as bench
from .outer_check import read
from .registration import HERE, digest

BAND = 2**20
SIGMA = Q(1, 8192)
EXPONENTS = (9, 10, 11, 76)


def tail(n):
    # Integral from BAND to infinity of E^n exp(-2 SIGMA E).
    d = 2 * SIGMA
    arg = d * BAND
    assert arg == 256
    # exp(256) > 10^111 by taking positive terms.
    assert sum(Q(256**k, factorial(k)) for k in range(401)) > 10**111
    return (
        Q(factorial(n), 10**111)
        * sum(arg**j / factorial(j) for j in range(n + 1))
        / d ** (n + 1)
    )


def estimate():
    # Uniform in every one of the scheduled preparations, including the pilots.
    for _x, alpha, beta, gamma, age, amp in bench.schedule():
        assert age + 8 <= 12 and abs(amp) == 1
        b2 = sum(Q(z) ** 2 for z in beta)
        room = Q(alpha) - abs(Q(gamma)) - 2 * SIGMA
        assert room >= 0 and room**2 >= b2
        assert (2 - Q(alpha)) ** 2 >= b2 + Q(gamma) ** 2
    a2 = Q(6, bench.TICKS**2)
    assert a2 * BAND**2 < Q(1, 64)
    phase = 12 * 4 * a2 * BAND**3
    src2 = det2 = 1 / (2 * SIGMA) ** 2
    odd2 = 2 / (2 * SIGMA) ** 4
    assert src2 * det2 <= bench.SCALE[0] ** 2
    assert src2 * odd2 <= bench.SCALE[1] ** 2
    # Cauchy-Schwarz on the omitted band. Both preparation and
    # either detector have squared norm tails bounded by tail(3).
    omitted = tail(3)
    assert omitted < Q(1, 10**88)
    assert (phase + omitted) * bench.DIGITS < Q(1, 10)
    # Fractional energy norm squared in the tail. The denominator
    # is at least integral of E^2 exp(-4E), equal to 1/32.
    lost = 32 * tail(2)
    assert lost < Q(1, 10**90)
    # The two tails of the planar power sums, in units before gain.
    # 0.999512 ^ 2048 < .369. On all tested sites |S| >= 1-|beta|² > .9.
    r = Q(999512, 10**6)
    assert r**2048 < Q(369, 1000)
    m = 1 + bench.DEGREE
    assert m == 2048 * 128
    remainder = 3 * (m + 1) * Q(369, 1000) ** 128 / (1 - r) ** 2
    assert remainder < Q(1, 10**42)
    return {
        "band": BAND,
        "steps_per_unit": bench.TICKS,
        "phase_error_below": "6e-26" if phase < Q(6, 10**26) else "1e-25",
        "norm_squared_tail_below": "1e-88",
        "relative_energy_tail_below": "1e-90",
        "series_remainder_below": "1e-42",
    }


def angles(n):
    return np.arange(n) * (2 * np.pi / n)


def waves(radial, angular):
    x, w = roots_legendre(radial)
    r = np.repeat(48 * (1 + x), angular)
    a = np.tile(angles(angular), radial)
    k = np.array([r * np.cos(a), r * np.sin(a)])
    # Use 4 sin²(phase/2) per link to avoid cancellation as a tends to zero.
    links = np.array([[1, 0], [0.5, sqrt(0.75)], [0.5, -sqrt(0.75)]]) @ k
    rates = []
    for j in EXPONENTS:
        a0 = sqrt(6) * 2.0**-j
        theta = 2 * np.arcsin(np.linalg.norm(np.sin(0.5 * a0 * links), axis=0) / 3)
        rates.append(theta * 2.0**j)
    return r, k, np.repeat(w * 48 / angular, angular), np.array([*rates, -rates[-1]]).T


def quadrature(n, radial, angular):
    # Use a real trial from the schedule with nonzero tilt on both axes.
    spec = next(s for s in bench.pulses() if s[0] == (-0.25, -0.5))
    origin, alpha, beta, g, age, scale = spec
    s = age + 1
    r, k, w, frequency = waves(radial, angular)
    values = (w * np.exp(-alpha * r + (np.array(beta) - 1j * np.array(origin)) @ k))[
        :, None
    ]
    evolved = values * np.exp(-1j * s * frequency)
    # Independent spherical average over smear width and planar shifts.
    x, weights = roots_legendre(n)
    az = angles(2 * n)
    xy = np.stack([np.cos(az), np.sin(az)], axis=-1)
    a = b = 0
    for v, weight in zip(x, weights / 2, strict=True):
        deriv = -v * r + 1j * sqrt(1 - v * v) * (xy @ k)
        shift = np.exp(g * deriv)
        d = shift @ evolved
        dd = (deriv * shift) @ evolved
        a += weight * (d * d + 2 * g * d * dd).mean(axis=0)
        b += weight * (2j * g * d**4).mean(axis=0)
    return scale * np.stack([a, b], axis=-1), spec


def make():
    checks = estimate()
    x, _ = quadrature(14, 112, 80)
    y, spec = quadrature(20, 152, 112)
    later = read("plane_later")
    at = later["calculated"]["L"][bench.pulses().index(spec)][1][0]
    ref = np.array(
        [
            complex(*z) * gain / bench.DIGITS
            for z, gain in zip(at, bench.SCALE, strict=True)
        ]
    )
    errors = abs(y - ref)
    assert abs(x - y).max() < 1e-9
    assert errors[-2].max() < 1e-10
    assert errors[-1].min() > 0.02
    ratios = errors[:2] / errors[1:3]
    assert ((3.99 < ratios) & (ratios < 4.01)).all()
    return {
        "target": digest(HERE / "plane_later.json"),
        "uniform": checks,
        "planar_check": {
            "pulse": bench.pulses().index(spec),
            "home": "L",
            "receiver": 0,
            "extra_wait": 1,
            "step_exponents": EXPONENTS,
            "errors_times_1e10": np.rint(errors[:-1] * 1e10).astype(int).tolist(),
            "reversed_error_times_1000": np.rint(errors[-1] * 1000)
            .astype(int)
            .tolist(),
            "refinement_difference_below": 1e-9,
        },
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
