"""Signed radial balances on a supplied static annulus. No material claim."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import asin, exp, sqrt
from pathlib import Path

from scipy.integrate import quad

from . import exterior

H = 0.01
S = 0.5
UNIT = 10**10
OUT = Path(__file__).with_suffix(".json")


def f(x):
    return 1 - H / x


def q0(x):
    return S * sqrt(f(x) / f(1)) / x


def weight(x):
    return S / (x * x * sqrt(f(1)) * (1 - q0(x) ** 2) ** 1.5)


def integral(func, lo=1):
    return quad(func, lo, 2, epsabs=1e-12, epsrel=1e-12)[0]


def panel(a, b):
    # W times log-lapse correction has signed integral a/140.
    def D(x):
        return (x - 1) ** 3 * (2 - x) ** 3 * (a + b * (2 * x - 3)) / weight(x)

    def A(x):
        return sqrt(f(x) / f(1)) * exp(D(x))

    def azimuth(x):
        q = S * A(x) / x
        return q / (x * sqrt(f(x) * (1 - q * q)))

    z = A(2)
    phi = integral(azimuth)
    return dict(
        even=a,
        odd=b,
        log_shift=0,
        weighted_shift=round(UNIT * a / 140),
        ratio=round(UNIT * z),
        angle=round(UNIT * phi),
        bend=round(UNIT * (phi + asin(S * z / 2) - asin(S))),
    )


def bounds():
    raw = exterior.OUT.read_bytes()
    assert json.loads(raw) == exterior.run()
    ref = exterior.window(Q(1, 100), Q(0), Q(0))
    z0, z1 = ref["outer_ticks_per_inner"]
    b0, b1 = ref["bend_radians"]
    eps = Q(1, 100000)
    tv = Q(1, 10000)
    assert z1 / (4 * (1 - eps)) < Q(3, 10)
    # For |D|<=tv, q<.51, f>=.99, the second derivative of the
    # azimuth integrand is below 2 throughout the integration interval.
    q = Q(51, 100)
    assert Q(1, 2) / (1 - tv) < q
    assert q**2 * (1 + 2 * q**2) ** 2 < 4 * Q(99, 100) * (1 - q**2) ** 5
    return dict(
        exterior_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        moment_errors=[str(eps)] * 2,
        optional_total_variation=str(tv),
        interval_ratio=[int(UNIT * z0 * (1 - eps)), int(UNIT * z1 / (1 - eps)) + 1],
        bend_lower=int(UNIT * (b0 - eps - eps / 3)),
        with_variation_upper=int(UNIT * (b1 + eps + eps / 3 + tv**2)) + 1,
    )


def read():
    return dict(**bounds(), controls=[panel(0, 0), panel(-0.8, 0), panel(0, 8)])


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
