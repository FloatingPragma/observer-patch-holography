"""Constant-field check on the unit static slice with supplied area and Wald terms."""

from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

from scipy.integrate import quad

OUT = Path(__file__).with_suffix(".json")
INPUT = OUT.with_name("current_ball.json")
STAR = 0.5
RADII = (1 / 4, 3 / 8, 1 / 2)


def q(x):
    return sqrt(1 - x * x)


def plateau(x):
    """U and ΔU from q/x² times the radial derivative of x² q U'."""
    w = q(x)
    u = STAR**2 / w**2
    du = 2 * x * STAR**2 / w**4
    ddu = 2 * STAR**2 / w**4 + 8 * x**2 * STAR**2 / w**6
    lap = w**2 * ddu - x * du + 4 * STAR**2 / w**2
    return u, lap


def cap(a, bank):
    if not 0 < a < 1:
        raise ValueError("cap must be inside the static patch")

    def integrate(fn):
        return quad(lambda x: 4 * pi * x**2 / q(x) * fn(x), 0, a, epsabs=1e-13)[0]

    def weighted(x):
        u, lap = plateau(x)
        return (q(x) - q(a)) / a * (-3 * u - lap)

    v = integrate(lambda x: plateau(x)[0])
    h = integrate(weighted)
    b = 4 * pi * a**2 * plateau(a)[0]
    r = a * STAR / q(a)
    y = 4 * pi**2 * r**2 / 3
    trials = []
    for k in (-1, 0, 1):
        area = -2 * pi * (k / 6) * h
        wald = -2 * pi * ((k + 1) / 6) * b
        trials.append(
            dict(
                six_lambda=k,
                eta_dA=area,
                wald=wald,
                total=y + area + wald,
                prediction=-pi * k * q(a) * v / a,
            )
        )
    return dict(
        a=a,
        R=r,
        Y=y,
        B=b,
        V=v,
        H=h,
        finite_Y={j: row["constant_control"] * r**2 for j, row in bank.items()},
        trials=trials,
    )


def report():
    raw = INPUT.read_bytes()
    bank = json.loads(raw)
    assert bank["centre"] == STAR
    return dict(
        scope="Conditional first variations on the constant conformal plateau. V integrates U. Totals use limiting Y.",
        input_sha256=sha256(raw).hexdigest(),
        m_star=STAR,
        caps=[cap(a, bank["levels"]) for a in RADII],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
