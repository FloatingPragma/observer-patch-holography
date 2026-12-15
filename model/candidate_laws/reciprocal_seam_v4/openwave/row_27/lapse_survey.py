"""Clock consistency on three fixed areal rims. Only comparison metrics."""

import json
from math import exp, pi, sqrt
from pathlib import Path

from scipy.integrate import quad

OUT = Path(__file__).with_suffix(".json")
PULSE = OUT.parent.parent / "row_26" / "compact_current.json"
U, W, V = RADII = (0.25, 0.375, 0.5)
BANDS = ((U, W), (W, V))


def q(r):
    return sqrt(1 - r * r)


def contrast():
    a, b, c = (1 / q(r) for r in RADII)
    weight = (b - a) / (c - a)
    best = 2 * (1 / U - 1 / V) / (c - a)
    return dict(
        weight=weight,
        best=best,
        minimum=2 * (1 / U - 1 / W) - best * (b - a),
        error_factor=(1 - weight) * a + weight * c,
        sign_minimum=2 * (q(U) / U) ** 3 * (c - a) - 2 * (1 / U - 1 / V),
    )


def collar(r, constant):
    return constant * q(r) + 1 / r - 2 * r


def release(r, constant):
    return constant * r**3 / q(r) - 1 + 2 * r * r


def taper(r):
    """Smoothly change from core to collar strictly below U."""
    t = (r - U / 2) / (U / 4)
    if t <= 0:
        return 0.0
    if t >= 1:
        return 1.0
    a, b = exp(-1 / t), exp(-1 / (1 - t))
    return a / (a + b)


def profile(r, constant, core):
    w = taper(r)
    return core if w == 0 else w * collar(r, constant) + (1 - w) * core


def moment(r, constant, core):
    """Volume derivative at fixed areal radius divided by 4π."""

    def inside(x):
        return 3 * x * x * profile(x, constant, core) / q(x)

    return quad(inside, 0, r, points=(U / 2, 3 * U / 4), epsabs=1e-12)[
        0
    ] - r**3 * collar(r, constant) / q(r)


def adjust(constant, ratio):
    base = moment(U, constant, 0)
    core = (1 / q(U) - ratio - base) / (moment(U, constant, 1) - base)
    return core


def infer(a, b, j, z):
    k = (b / a) * exp(-j) / z
    if j <= 0 or k <= 1:
        raise ValueError("inconsistent with ordered positive radii")
    y = (k - 1) / (k * exp(2 * j) - 1)
    return y, exp(2 * j) * y


def target(step):
    """Comparison N²=F=q²−2 step/r. Recover the apparent optical middle twice."""

    def lapse(x):
        return sqrt(1 - x * x - 2 * step / x)

    def pair(a, b):
        j = quad(lambda x: 1 / (x * lapse(x)), a, b)[0]
        return infer(a, b, j, lapse(b) / lapse(a))

    return [pair(U, W)[1], pair(W, V)[0]]


def report():
    panel = contrast()
    constant = panel["best"]
    sources = json.loads(PULSE.read_bytes())
    arms = {}
    for name in ("wide", "narrow"):
        caps = sources[name]["caps"]
        energy = caps["static_energy"]
        core = adjust(constant, caps["normal_integral"] / energy)
        arms[name] = dict(
            core=core,
            eta_delta_area_fixed_volume=[
                -2 * pi * energy * q(r) * moment(r, constant, core) / r for r in RADII
            ],
        )
    return dict(
        scope="Conditional comparisons with unit horizon. No measured clock transfer.",
        slopes_per_T=panel,
        release_per_T=[release(r, constant) for r in RADII],
        pulse=arms,
        step=0.0001,
        target_middle=target(0.0001),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
