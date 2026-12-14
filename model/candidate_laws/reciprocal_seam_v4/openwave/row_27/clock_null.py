"""A signed annular null comparison from three directional regional records."""

from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from . import clock_closure as cc
from ..row_26 import stress_balance as stress

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**9
RADII = np.arange(1, 4)
DIFF = np.array([5, -8, 3])


def pack(x):
    return np.rint(np.asarray(x) * UNIT).astype(np.int64).tolist()


def survey(data, name):
    def hist(k):
        return np.array(data["cases"][k]["channels"]) / data["scale"]

    base = hist("reference")
    signal = hist(name)
    slopes = -((signal - base) * np.log(base)).sum(axis=1)
    reads = np.array([stress.tickets(v) @ slopes / 600 for v in stress.SPEED])
    rest, plus, minus = reads
    # Put each contraction on the calibrated 190-ticket scale.
    energies = RADII * rest * 600 / 190
    null = RADII * (0.5 * (plus + minus) - rest) * (16 / 9) * 600 / 190
    return dict(
        per_setting=pack(reads),
        rest=pack(energies),
        radial_null=pack(null),
        annular_null=pack(DIFF @ null),
    )


def integral(f, radius):
    return sum(quad(f, i, i + 1, epsabs=1e-10)[0] for i in range(radius))


def h(x):
    # Same first two moments and interpolation as clock_closure.control.
    a = 5670 / 89
    b = (162 - 7 * a / 3) * 84 / 125
    if x <= 1:
        return a * (1 - (1 - x * x) ** 3)
    if x <= 2:
        return a + b * (x - 1) ** 3 * (10 - 15 * (x - 1) + 6 * (x - 1) ** 2)
    # Continue m=xh with nonnegative derivative and the third moment 390.
    u = x - 2

    def tail(j):
        return 2 + 2 / (j + 2) - (1 - u) ** (j + 1) + j / (j + 2) * (1 - u) ** (j + 2)

    w = 0.6092819444853095
    return (a + b) * (w * tail(10) + (1 - w) * tail(11)) / x


def pressure(n):
    # Integrate the radial lapse derivative by parts on each ball.
    return np.array(
        [
            -0.5
            * integral(
                lambda x: (r * r - 3 * x * x) * n(x) + (r * r - x * x) * h(x),
                r,
            )
            for r in RADII
        ]
    )


def bump(u):
    return (1 - u**2) ** 3 if abs(u) < 1 else 0.0


def basis(x):
    a = 2 * x - 1
    return np.array([bump(a), a * bump(a), bump(a - 4)])


def complete():
    # Synthetic calibration of the unobserved inner and outer regions.
    # All controls share this continuation. No light data enter the solve.
    zero = pressure(lambda _: 0)
    columns = np.array([pressure(lambda x: basis(x)[j]) - zero for j in range(3)])
    return np.linalg.solve(columns.T, [6, 60, 210] - zero)


def trial(key, coefficients):
    def n(x):
        u = 2 * x - 3
        v = {"base": 0, "old": 2000, "blind": 160000 * (u**2 - 3 / 11)}[key]
        return coefficients @ basis(x) + v * bump(u) * u

    def sweep(x):
        a = sqrt(1 - 0.25 / x**2)
        return (h(x) / a + n(x) / a**3) / (2 * x**2)

    ps = pressure(n)
    return dict(
        pressure=pack(ps),
        annular_null=pack(360 + DIFF @ ps),
        echo=pack(quad(lambda x: h(x) - n(x), 1, 2)[0]),
        bend=pack(quad(sweep, 1, 2)[0]),
        interior_clock=pack(n(1.25)),
    )


def read():
    raw = cc.regional.OUT.read_bytes()
    d = json.loads(raw)
    timing = cc.OUT.read_bytes()
    assert json.loads(timing)["regional_sha256"] == sha256(raw).hexdigest()
    params = complete()
    return dict(
        unit=UNIT,
        manifest_sha256=d["chart"]["manifest_sha256"],
        timing_sha256=sha256(timing).hexdigest(),
        holders=d["chart"]["holders"],
        measured={k: survey(d, k) for k in ("uniform", "matched")},
        synthetic_continuation=pack(params),
        synthetic={k: trial(k, params) for k in ("base", "old", "blind")},
        measured_lapse=None,
        measured_bend=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
