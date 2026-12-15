"""A finite Maxwell plateau and a time-integrated test for a material source."""

import json
from math import cos, e, pi, sqrt
from pathlib import Path

import sympy as sp

from .sky_pair import variance

OUT = Path(__file__).with_suffix(".json")
HALF = sp.Rational(1, 2)


def pulse():
    r, t, x = sp.symbols("r t x")
    u = (r - 2) / 2
    # Taper on 2...4. Inside it is one, beyond it is zero.
    f = 1 - 10 * u**3 + 15 * u**4 - 6 * u**5
    first = sp.diff(f, r)
    second = sp.diff(first, r)
    energy_pi = sp.integrate(r**4 * first**2, (r, 2, 4)) / 3
    # E at C is the derivative of t times the mean initial field on the sphere.
    mean = f + r * first / 3
    centre = sp.diff(r * mean, r).subs(r, t)
    # D at distance one on +x. For 1.5 <= t <= 2.5, the near end of
    # the sampling sphere lies inside the plateau, the far end in the taper.
    curl = 2 * first + r * second / 2
    probe = -sp.integrate((1 + r * r - t * t) * curl, (r, 2, 1 + t)) / 4

    def average(p, mark):
        return sp.integrate(
            sp.Rational(15, 16) * (1 - x * x) ** 2 * p.subs(t, mark + HALF * x),
            (x, -1, 1),
        )

    return energy_pi, average(centre, 3), average(probe, 2)


def gain():
    return sqrt(2 / variance(float(HALF)))


def hit(q):
    """Real pointer hit averaged over the six signed axis choices."""
    return (1 + (2 + cos(gain() * float(q))) / (3 * e)) / 2


def report():
    energy_pi, centre, probe = pulse()

    def record(c, d):
        return {
            "C_Ey_0": 1,
            "C_Ey_3": str(c),
            "D_Bz_2": str(d),
            "C_Ey_6": 0,
            "D_Bz_6": 0,
            "hits": [round(hit(q), 13) for q in (1, c, d, 0, 0)],
        }

    return {
        "scope": "supplied coherent mixtures, limiting source-free Maxwell comparison",
        "half_window": str(HALF),
        "lambda_over_pi": round(gain() / pi, 12),
        "energy_over_pi": str(energy_pi),
        "double_radius_energy_over_pi": str(8 * energy_pi),
        "pulse": record(centre, probe),
        # At six both delays have left the shorter pulse. The larger
        # preparation has a later last reading, made at twelve.
        "double_radius": {
            "C_Ey_0": 1,
            "C_Ey_3": 1,
            "D_Bz_2": 0,
            "C_Ey_12": 0,
            "D_Bz_12": 0,
            "hits": [round(hit(q), 13) for q in (1, 1, 0, 0, 0)],
        },
        "blank": round(hit(0), 13),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
