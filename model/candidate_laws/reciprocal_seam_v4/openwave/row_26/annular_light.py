"""Conditional optical transfer from two compact scalar entropy slopes."""

from hashlib import sha256
import json
from math import asin, atanh, pi, sqrt
from pathlib import Path

from scipy.integrate import quad

from . import compact_current as pulse

OUT = Path(__file__).with_suffix(".json")
U, V, SINE = 0.28, 0.40, 0.40
EMISSION = -0.16


def q(r):
    return sqrt(1 - r * r)


def source(slopes):
    """Use only the first two slopes to estimate η μ and forecast the last."""
    i, j, k = pulse.CAPS
    yi, yj = slopes
    ei, ej = i * yi / (2 * pi), j * yj / (2 * pi)
    normal = (ej - ei) / (q(i) - q(j))
    energy = ei + q(i) * normal
    return energy / 4, 2 * pi / k * (energy - q(k) * normal)


def transfer(tilt=0.0):
    """Fixed endpoint first derivatives per mass length, in horizon units."""
    impact = SINE * U / q(U)

    def integrate(fn):
        return quad(fn, U, V, epsabs=1.0e-14)[0]

    def sine(r):
        return impact * q(r) / r

    def path(r):
        return 1 / (q(r) ** 2 * sqrt(1 - sine(r) ** 2))

    def angular(r):
        return path(r) * impact * q(r) ** 2 / r**2

    def weight(r):
        return angular(r) / (1 - sine(r) ** 2)

    def radial(r):
        return -1 / (r * q(r) ** 2)

    def lapse(r):
        return radial(r) + tilt * r

    shift = integrate(
        lambda r: angular(r) * radial(r) - weight(r) * lapse(r)
    ) / integrate(weight)

    def bearing(r):
        return sine(r) * (shift + lapse(r)) / sqrt(1 - sine(r) ** 2)

    time = (
        2
        * q(U)
        * integrate(
            lambda r: path(r) * (lapse(U) - lapse(r) - (1 - sine(r) ** 2) * radial(r))
        )
    )
    return dict(
        angle=integrate(angular),
        blank=[asin(sine(U)), asin(sine(V)), 2 * q(U) * integrate(path)],
        log_impact_slope=shift,
        slopes=[bearing(U), bearing(V), time],
    )


def report():
    data = pulse.OUT.read_bytes()
    arms = json.loads(data)
    result = {}
    base = transfer()
    bound = 2 * (atanh(V) - atanh(U)) / sqrt(1 - SINE**2)
    for name in ("wide", "narrow"):
        y = arms[name]["caps"]["slopes"]
        mass, hold = source(y[:2])
        result[name] = dict(
            input=y[:2],
            eta_mu=mass,
            predicted_last=hold,
            held_last=y[2],
            eta_slopes=[mass * x for x in base["slopes"]],
        )
    return dict(
        scope="Static exterior and area balance assumed. Radians and horizon times. No measured optical response.",
        order=["launch", "arrival", "return_interval"],
        compact_sha256=sha256(data).hexdigest(),
        radii=[U, V],
        emission=EMISSION,
        blank_return_deadline=EMISSION + bound,
        transfer=base,
        tilt_one_slopes=transfer(1)["slopes"],
        arms=result,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
