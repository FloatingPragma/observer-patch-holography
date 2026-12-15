"""A supplied causal display delay on the common-sign product, without flight."""

import json
from math import exp, log1p, sqrt
from pathlib import Path

from scipy.special import gammainc

from . import mark_echo as m

OUT = Path(__file__).with_suffix(".json")
SCALE = 2.0  # display intervals
GAIN = 0.5


def integrals(y):
    """Blank density at y and integrals through y of f, f h and f h²."""
    if y <= 0:
        return 0.0, 0.0, 0.0, 0.0
    x = y / SCALE
    f = exp(-x) * x**3 / (6 * SCALE)
    p, q, r = (float(gammainc(k, x)) for k in (4, 3, 2))
    return f, p, -sqrt(2) * SCALE * f, 2 * p - 4 * q + 3 * r


def delay(b, k, gain=GAIN):
    return 2 * gain * SCALE * b * sqrt(1 - 1 / k)


def yes(y, b, k, t, gain=GAIN):
    """Exact probability for one trial with K equal pair weights."""
    assert t >= 0 and b >= 0 and k >= 1 and abs(gain) <= 1
    _, p, cross, two = integrals(y)
    a = t * b * sqrt((1 - 1 / k) / 2)
    c = exp(-k * log1p(t * b / k))
    return p + c * (2 * gain * a * cross + a * a * (two - p))


def report():
    centre, _, pulse, _ = m.packet()
    b = float((abs(pulse) ** 2).sum())
    arms = []
    for k in (1, 2, 5, m.N**4):
        d = delay(b, k)
        rows = []
        for y in (1, 6, 12):
            f, p, _, _ = integrals(y)
            rows.append(
                dict(
                    deadline=y,
                    blank=p,
                    slope=-d * f,
                    unit=yes(y, b, k, 1),
                    reversed_unit=yes(y, b, k, 1, -GAIN),
                )
            )
        arms.append(dict(pairs=k, delay_slope=d, trials=rows))
    return dict(
        scope="Supplied display delay after coherent receipt. No path or mass inference.",
        sweeps_per_unit=m.N,
        centre=centre,
        width=m.WIDTH,
        b=b,
        scale=SCALE,
        gain=GAIN,
        arms=arms,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
