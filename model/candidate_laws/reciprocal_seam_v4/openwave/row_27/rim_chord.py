"""A delay and a direction for one ray through a transparent static ball."""

from fractions import Fraction as F
from hashlib import sha256
from math import acos, cos, exp, sqrt, sin
from pathlib import Path
import json

from ..row_26 import interior_stress as src

OUT = Path(__file__).with_suffix(".json")
SINE = F(3, 4)


def bounds(area):
    """Lower bounds even with a nonmonotone lapse inside the clock envelope."""
    z = 1 + src.EPS
    b = SINE
    loss = F(".00026")
    coefficient = F("1.13")
    assert (1 - loss**2 / 2 + loss**4 / 24) * z < 1
    assert coefficient**2 * (z**2 - b**2) < b**2
    d = 3 * src.NET / (2 * area)
    bend = 2 * coefficient * (1 - b**3) * d / 3 - 2 * loss
    assert d > src.EPS
    delay = 2 * F(".119") * (d - src.EPS) / z
    return dict(
        flat_area_cap=float(area),
        bend_lower_rad=float(bend),
        one_way_delay_over_R_lower=float(delay),
    )


def chord(a, b, n):
    """Numerical control. Integrate in the local direction angle from tangency."""
    from scipy.integrate import quad
    from scipy.optimize import brentq

    u = a + b
    k = u / (1 - 2 * u)
    beta = float(SINE)
    end = acos(beta)

    def term(theta, p):
        w = beta / cos(theta)

        def radius(x):
            return x * exp(k * (1 - x ** (n - 1)) / (n - 1))

        x = brentq(lambda x: radius(x) - w, 0, 1, xtol=1.0e-15)
        y = sqrt(1 - 2 * (a * x**4 + b * x ** (n - 1)))
        return (w * w / beta) ** p / (y * (1 - k * x ** (n - 1)))

    phi, time = [
        2
        * quad(
            term, 0, end, args=(p,), points=[end - 50 / n], epsabs=1e-13, epsrel=1e-13
        )[0]
        for p in (0, 1)
    ]
    return dict(
        angular_sweep=phi,
        bend=phi - 2 * end,
        time_over_R=time,
        delay_over_R=time - 2 * sin(phi / 2),
    )


def run():
    raw = src.OUT.read_bytes()
    record = json.loads(raw)
    assert record["clock_excess_cap"] == float(src.EPS)
    assert record["assumed_net_after_ceiling_errors"] == float(src.NET)
    c = record["synthetic"]
    return dict(
        source=record["source"],
        inputs={src.OUT.name: sha256(raw).hexdigest()},
        launch_sine=float(SINE),
        conditional=[bounds(v) for v in (F(".614"), F(1), F(20))],
        flat_control=chord(0, 0, c["power"]),
        tension_control=chord(c["a"], c["b"], c["power"]),
        measured_delay=None,
        measured_bend=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
