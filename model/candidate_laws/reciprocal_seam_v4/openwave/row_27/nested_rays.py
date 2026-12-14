"""Predict timing, light bending and average release from nested rim records."""

from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

from scipy.integrate import quad
from ..row_26 import speed_area as shape

OUT = Path(__file__).with_suffix(".json")
LEFT, RIGHT, B = 1.5, 2.5, 0.75


def contrast(x, profile):
    # Annular synthetic controls in units of a common positive scale.
    base = 1.5 + 2 * (x * x - 1)
    z = 16 * ((x - 1) * (2 - x)) ** 3 if 1 < x < 2 and profile == "hidden" else 0.0
    a = 0 if profile == "clock" else base
    c = 0 if profile == "space" else base + z
    return 3 * a / x**3, -c / x**3


def means(start, stop, reader):
    B0, n0 = reader(start)
    B1, n1 = reader(stop)
    factor = 2 / (stop**2 - start**2)
    return dict(
        spatial=factor * (stop**3 * B1 - start**3 * B0) / 3,
        release=factor * (start**3 * n0 - stop**3 * n1),
    )


def held(reader, lo=LEFT, hi=RIGHT, b=B):
    # No potential, stress or ray derivative is an input to these predictions.
    def C(x):
        return -(x**3) * reader(x)[1]

    def AC(x):
        shape, n = reader(x)
        return x**3 * (shape / 3 - n)

    def polar(x):
        return b / (x**3 * sqrt(x**2 - b * b))

    def ratio(x):
        return polar(x) * (3 / x + x / (x**2 - b * b))

    def by_parts(f, w, negative_derivative):
        inside, _ = quad(
            lambda x: f(x) * negative_derivative(x), lo, hi, epsabs=2e-13, epsrel=2e-13
        )
        return f(hi) * w(hi) - f(lo) * w(lo) + inside

    spacing = by_parts(C, lambda x: x**-3, lambda x: 3 * x**-4)

    def delay(x):
        return 1 / (x * sqrt(x**2 - b * b))

    def slope(x):
        return delay(x) * (1 / x + x / (x * x - b * b))

    echo = by_parts(AC, delay, slope) - hi**2 * spacing / sqrt(hi**2 - b * b)
    return dict(log_spacing=spacing, bend=by_parts(AC, polar, ratio), half_echo=echo)


def read():
    source = json.loads(shape.OUT.read_bytes())
    B0 = source["fixed_volume_if_stationary"]["inner"]["shape_over_kappa"]
    profiles = {}
    for name in ("equal", "space", "clock", "hidden"):

        def survey(x, name=name):
            return contrast(x, name)

        profiles[name] = dict(
            records=[
                dict(radius=x, shape=survey(x)[0], lapse=survey(x)[1])
                for x in (1.0, 1.5, 2.0, 2.5, 3.0)
            ],
            shells=[
                means(a, b, survey)
                for a, b in [(1.0, 2.0), (2.0, 3.0), (1.0, 1.5), (1.5, 2.0)]
            ],
            prediction=held(survey),
        )
    assert all(
        abs(value - contrast(j, "equal")[0]) < 1e-11 for j, value in enumerate(B0, 1)
    )
    # Error gains for uniform errors in A and C, with the lottery mean resolved.
    wc = 2 / LEFT**3
    wb = 2 * B / (LEFT**3 * sqrt(LEFT**2 - B**2))
    return dict(
        chart=source["chart"],
        source_sha256=sha256(shape.OUT.read_bytes()).hexdigest(),
        predicted_shape_over_kappa=B0,
        launch_sine=B / LEFT,
        radii=[LEFT, RIGHT],
        synthetic=profiles,
        log_gain_C=wc,
        bend_gain_each=wb,
        measured_gravity=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
