"""Two weighted release comparisons, conditional on the static exterior survey."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import exp, sqrt
from pathlib import Path

from scipy.integrate import quad

from . import weak_exterior as survey

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
CENTRE = 1.5
WIDTH = 0.001
SCALE = 0.0001


def integral(func):
    return quad(
        func,
        1,
        2,
        points=(CENTRE - WIDTH, CENTRE, CENTRE + WIDTH),
        epsabs=1e-13,
        epsrel=1e-13,
    )[0]


def shape(x):
    """D and D' of the signed control."""
    t = (x - CENTRE) / (2 * WIDTH) + 0.5
    if not (0 < t < 1):
        return 0.0, 0.0
    y = t * (1 - t)
    lobe = y**3 * (1 - 2 * t)
    slope = (3 * y**2 * (1 - 2 * t) ** 2 - 2 * y**3) / (2 * WIDTH)
    q2 = survey.q0(x) ** 2
    dq = survey.H / (2 * x * x * survey.f(x)) - 1 / x
    dw = -2 / x + 3 * q2 * dq / (1 - q2)
    gain = SCALE / survey.weight(x)
    return gain * lobe, gain * (slope - dw * lobe)


def azimuth(x):
    q = survey.q0(x) * exp(shape(x)[0])
    return q / (x * sqrt(survey.f(x) * (1 - q * q)))


def release(x):
    """Return Rj, with j positive inwards at release."""
    return survey.H / (2 * x * x) + survey.f(x) * shape(x)[1]


def profile(weight):
    def density(x):
        return weight(x) / (x * x * survey.f(x))

    norm = integral(density)
    return dict(
        normalization=round(UNIT * norm),
        moment=round(UNIT * integral(lambda x: weight(x) * shape(x)[1])),
        average=round(
            UNIT * integral(lambda x: density(x) * 2 * x * x * release(x)) / norm
        ),
    )


def run():
    raw = survey.OUT.read_bytes()
    reference = json.loads(raw)
    assert reference == survey.read()
    amp = Q(1, 10000)
    assert float(amp) == SCALE and WIDTH == 0.001
    tv = amp * 40 / 250
    assert tv <= Q(reference["optional_total_variation"])
    eps = Q(reference["moment_errors"][0])
    h = Q(1, 100)
    assert survey.H == float(h)
    return dict(
        weak_exterior_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        constant_moment_interval=[int(UNIT * (h - 4 * eps)), int(UNIT * (h + 4 * eps))],
        signed_control=dict(
            radius_ratio=CENTRE,
            half_width=WIDTH,
            amplitude=SCALE,
            total_variation_bound=str(tv),
            total_variation=round(UNIT * integral(lambda x: abs(shape(x)[1]))),
            rj_reference=round(UNIT * survey.H / (2 * CENTRE**2)),
            rj_control=round(UNIT * release(CENTRE)),
            azimuth=round(UNIT * integral(azimuth)),
            constant=profile(lambda x: 1),
            angular_tail=profile(lambda x: survey.integral(survey.weight, x)),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
