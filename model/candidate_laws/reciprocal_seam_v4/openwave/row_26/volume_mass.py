"""An observer-volume weighing instrument. Exact network and round controls."""

from fractions import Fraction as R
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq


def elasticity(u, b):
    return 1.5 * u / (1 + b * u)


def mean(u0, u1, b, weight):
    def integral(fn):
        return quad(fn, u0, u1, epsabs=1e-13, epsrel=1e-13)[0]

    return integral(lambda u: weight(u) * (1 + b * u) ** 1.5) / integral(weight)


def profile_free(ratio, error):
    bounds = []
    for w in (ratio - error, ratio + error):
        x = w ** (2 / 3)
        assert 0 < x < 3
        bounds.extend((x - 1, 4 * (x - 1) / (3 - x)))
    return [min(bounds), max(bounds)]


def invert(ratio, weight):
    # These calibration bands are not a catalogue selection.
    def residual(b):
        return mean(0.75, 1, b, weight) / mean(0, 0.25, b, weight) - ratio

    return brentq(residual, -0.1, 0.1, xtol=1e-14)


def round_survey(h, epsilon):
    # C at R=1. U=2(1-1/r) on the optical annulus 1<=r<=2.
    c = sqrt(1 - h)

    def vol(r, optical):
        f = 1 - h / r
        return 4 * pi * r * r * (c**3 / f**2 if optical else 1 / sqrt(f))

    def region(a, b):
        return [quad(lambda r: vol(r, optical), a, b)[0] for optical in (False, True)]

    p, q = region(1, 8 / 7), region(8 / 5, 2)
    ratio = (q[0] / q[1]) / (p[0] / p[1])

    # Optical survey supplied separately to the inverse. No mass parameter
    # enters invert(), only an integration weight (constant scale cancels).
    def weight(u):
        r = 2 / (2 - u)
        return vol(r, True) * r * r / 2

    gain = c  # capacity/(8*pi) in C units
    b = invert(ratio, weight)
    return dict(
        proper_optical=[p, q],
        relative_volume=ratio,
        gain=gain,
        b=b,
        mu=gain * b,
        clock=sqrt(1 + b),
        ratio_error=epsilon,
        b_interval=profile_free(ratio, epsilon),
        mu_interval=[gain * invert(ratio + t, weight) for t in (-epsilon, epsilon)],
    )


def network():
    # Two optical channels with an interior cross connection, unit potential
    # at endpoints 4 and 5. Inner endpoints 0 and 1 are grounded.
    edges = [(0, 2, 1), (1, 3, 3), (2, 3, 1), (2, 4, 2), (3, 5, 1)]

    def L(f):
        v = [R(0)] * 6
        for i, j, w in edges:
            x = w * (f[i] - f[j])
            v[i] += x
            v[j] -= x
        return v

    u = [R(0), R(0), R(11, 19), R(6, 19), R(1), R(1)]
    v = L(u)
    assert v[2] == v[3] == 0
    cost = sum(v[4:])

    # Harmonic interpolation of boundary values, then a bulk change.
    def calculate(x):
        f = [R(1), R(1), 1 + R(10, 19) * x, 1 + R(2, 19) * x, 1 + x, R(1)]

        def flux(field):
            d = L(field)
            return sum(d[4:]), sum(u[i] * d[i] for i in (2, 3))

        assert L(f)[2:4] == [0, 0]
        boundary = sum(a * b for a, b in zip(v, f, strict=True))
        base = flux(f)
        f[2] += R(1, 50)
        changed = flux(f)
        assert base[0] == boundary == sum(changed)
        return dict(
            boundary=str(boundary),
            survey=str(base[0]),
            changed_flux=str(changed[0]),
            residual=str(changed[1]),
        )

    return dict(
        capacity=str(cost),
        outer_weights=[str(x / cost) for x in v[4:]],
        trial=calculate(R(1, 10)),
    )


def read():
    source = Path(__file__).parents[1] / "row_27" / "threshold_clock.json"
    data = json.loads(source.read_bytes())
    n = data["B_to_C_first_last"][-1]
    lo, hi = map(R, data["B_affine_drift_open"])
    assert -1 / n < lo < 0 < hi < 1 / n

    def allowed(b):
        return [float((1 + b) ** (-p)) for p in (2, 3)]

    return dict(
        threshold_sha256=sha256(source.read_bytes()).hexdigest(),
        panel_sha256=data["panel_sha256"],
        equal_ticks_F_J_lower=allowed(hi),
        equal_ticks_F_J_upper=allowed(lo),
        # Geometric controls only.
        network=network(),
        round=round_survey(0.01, 0.0001),
        blank=round_survey(0, 0.0001),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
