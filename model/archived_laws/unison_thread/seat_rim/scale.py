"""Which round information metric can carry the same price at two radii?"""

from math import pi, log, tan, sin, cos, sqrt
import json
from scipy.optimize import brentq
from . import read

COST = log(4) / 4


def phi(x):
    return sin(x) ** 2 - 1.5 * (x - sin(x) * cos(x)) / tan(x)


def volume(m, x):
    return 16 * pi * m**1.5 * (x - sin(x) * cos(x))


def area(m, x):
    return 16 * pi * m * sin(x) ** 2


def panel(q, x, m, dm):
    """Reference derivatives per change in q, holding this reader's volume."""
    s = sin(x) ** 2
    z = phi(x)
    cost_rate = COST * (s - q * dm / m * (s - z))
    area_rate = 16 * pi * dm * z
    return dict(
        m=m,
        dm=dm,
        phi=z,
        ratio=z / s,
        dK=cost_rate,
        dA=area_rate,
        price=cost_rate / area_rate if area_rate else None,
    )


def direct(q, x, m, dm, step):
    """Solve the finite rim displacement independently of the slope formula."""
    m1 = m + step * dm
    y = brentq(lambda y: volume(m1, y) - volume(m, x), 0, pi / 6, xtol=1e-15)
    return area(m1, y) - area(m, x), COST * ((q + step) * sin(y) ** 2 - q * sin(x) ** 2)


def report():
    result = {}
    for m in (0, 1):
        a, b = (read.stat(m, g) for g in (0, 1))
        q = a["q"]
        x = a["angle"]
        readers = {"294": (q, 1), "0": (1, 0), "joint": (1 + q, 1)}
        n = 192
        diff = b["b"] - a["b"]
        se = sqrt((2 - a["b"] ** 2 - b["b"] ** 2) / n)
        result[str(m)] = dict(
            ref=a,
            change=b,
            local={k: panel(q, x, *v) for k, v in readers.items()},
            signal=diff,
            standard_errors=diff / se,
            imposed_angle_control=(b["q"] - q) * sin(x) ** 2,
            half_radius_ratio=(1 - cos(x)) / (2 * sin(x) ** 2),
        )
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
