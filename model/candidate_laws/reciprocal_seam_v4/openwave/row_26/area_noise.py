"""One-record information for the paired scalar and gradient detector."""

from hashlib import sha256
import json
from math import log, pi, sinh, sqrt
from pathlib import Path

from scipy.integrate import quad

from . import area_counts as counts
from . import current_ball as ball

OUT = Path(__file__).with_suffix(".json")


def information(level, order=12):
    """Beam axes aligned. Divide derivatives by R^4 lambda^2 throughout."""
    _, n, scalar, gradient, stop = ball.mode_data(level, order)
    q = n / (1 + n)
    full = (scalar**2 + gradient**2) / (n * (1 + n))
    info = float(full @ (1 - q**stop))
    entropy = counts.aperture(level, order)["entropy"]
    return dict(
        bins_per_channel=len(n),
        clipped_information=info,
        unclipped_information=float(full.sum()),
        rescaled_information=info * 2**level,
        clipped_sd_needed=entropy / sqrt(info),
        regional_sd_needed=ball.LIMIT / sqrt(info),
        gain_per_unit_sd=sqrt(info),
    )


def limiting_factor():
    """Integral of the rescaled information. The proof uses the full integral."""

    def kernel(x):
        h2 = 4 * pi**2 * x / sinh(pi * x) ** 2
        return 16 * pi**2 / 9 * x * h2 * ((5 * x * x - 1) ** 2 + (1 + x * x) ** 2)

    total = quad(kernel, 1, 20, epsabs=1e-11)[0]
    for k in range(1, 31):
        start = 2.0 ** (-k)
        total += start * quad(kernel, start, 2 * start)[0]
    return total


def broad(arm):
    """Coherently combine [1/4,1] before counting. Recover power from three rates."""
    mode = arm["one_mode"]
    p, left, right = mode["no_click"]
    power = -log(2 * left / p - (right / p) ** 2) / (2 * mode["strength"] * p)
    speed = arm["flat_speed"]
    scale = arm["flat_radius"] ** 4 * (1 - speed) / (1 + speed)
    slope = -(p**2) * power / scale
    return dict(
        speed=arm["speed"],
        zero_rate=p,
        zero_slope=slope,
        information=slope**2 / (p * (1 - p)),
    )


def report():
    raw = counts.BEAM.read_bytes()
    src = json.loads(raw)
    factor = limiting_factor()
    return dict(
        scope="Predicted information in one word at the reference. No calibration of geometric area.",
        group=src["group"],
        manifest_sha256=src["manifest_sha256"],
        source_sha256=sha256(raw).hexdigest(),
        levels={str(k): information(k) for k in (4, 6, 8, 9)},
        limiting_rescaled_information=factor,
        limiting_sd_per_sqrt_refinement=ball.LIMIT / sqrt(factor),
        broad_controls=[broad(a) for a in src["arms"]],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
