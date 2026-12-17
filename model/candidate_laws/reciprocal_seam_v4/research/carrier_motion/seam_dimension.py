"""Upper dimension bound for a homogeneous isotropic scalar reading.

No detector separation, choice of normal coordinate or propagation law
is provided to the finite reader. Bounds on input means are conditional.
"""

import json
from fractions import Fraction as Q
from math import comb, factorial

import numpy as np

from .registration import HERE, digest

DATA = HERE / "seam_dimension_signs.json"


def certificate():
    # The four-dimensional spherical mean is sum (-x^2/4)^n / n! (n+1)! .
    # Put t=x^2/25. On t in [0,1] use a Bernstein basis for the lower sum.
    c = [Q(-25, 4) ** j / (factorial(j) * factorial(j + 1)) for j in range(9)]
    b = [sum(c[j] * Q(comb(i, j), comb(7, j)) for j in range(i + 1)) for i in range(8)]
    at_five = [sum(c[:j]) for j in [8, 9]]
    deriv = [sum(Q(2 * i, 5) * a for i, a in enumerate(c[:j])) for j in [8, 9]]
    assert all(v > Q(-2, 15) for v in b)
    upper = max(map(abs, at_five)) ** 2 + max(map(abs, deriv)) ** 2
    assert upper < Q(4, 225)
    return {
        "bernstein_seventh": list(map(str, b)),
        "at_five": list(map(str, at_five)),
        "derivative": list(map(str, deriv)),
        "squared_envelope": str(upper),
    }


def continuum(s):
    # Three boxes of width 4 in units of the range, modulated at s.
    # h = sinc(2(E-s))^6. Full-line integrals by convolution of six boxes.
    def spline(x):
        return (
            sum((-1) ** j * comb(6, j) * max(Q(0), x + 3 - j) ** 5 for j in range(7))
            / 120
        )

    pi_lo, pi_hi = Q(314159, 100000), Q(314160, 100000)
    series = [
        sum((-1) ** k * s ** (2 * k + 1) / factorial(2 * k + 1) for k in range(j))
        for j in (17, 18)
    ]
    den = [s * pi_lo * spline(0) / 2, s * pi_hi * spline(0) / 2 + 1 / (1280 * s**4)]
    num = [p * x * spline(Q(1, 4)) / 2 for p in [pi_lo, pi_hi] for x in series]

    # Negative-frequency tail is bounded in absolute integral. Multiplication
    # of a leg by 1-sinc^2(R u/2) costs at most 4*pi/R in the two-leg integral.
    def ratio(extra):
        w = [
            a / b
            for a in (
                min(num) - 1 / (320 * s**5) - extra,
                max(num) + 1 / (320 * s**5) + extra,
            )
            for b in (den[0] - extra, den[1] + extra)
        ]
        return [float(min(w)), float(max(w))]

    return {
        "full": ratio(0),
        "local_reference_128": ratio(4 * pi_hi / 128 * (pi_hi * spline(0) / 2)),
    }


def read(panel, digits):
    b = panel["box_writes"]
    lag = np.array(panel["marks"]) - panel["marks"][0]
    assert np.array_equal(lag, np.arange(3 * b - 2))

    def means(name):
        s = np.array(panel[name]) / digits
        return s[:, :, 0] + 1j * s[:, :, 1]

    p = means("same_and_remote")
    n = means("opposite_polarity")
    assert np.min(abs(p)) > 0.135 and np.min(abs(n)) > 0.135
    c = np.log(p / n) / 2
    assert np.max(abs(c)) < 1.00001 and abs(c[0, 0] - 1) < 1e-6
    assert np.max(abs(c.imag)) < 1.001
    box = np.ones(b) / b
    v = box
    for _ in range(5):
        v = np.convolve(v, box)
    v = v[len(c) - 1 :]
    v[1:] *= 2
    assert abs(sum(v) - 1) < 1e-13

    def report(w, value):
        local, remote = (v * np.exp(1j * lag * w) @ value).real
        # 1e-8 per input component and log error <1.1e-7 cost
        # <2.3e-7 on the square. Reserve 2.5e-7 per weighted value.
        assert local > 2.5e-7
        bounds = [
            (remote + a * 2.5e-7) / (local + d * 2.5e-7)
            for a in (-1, 1)
            for d in (-1, 1)
        ]
        return {
            "variance": float(local),
            "comparison": float(remote),
            "normalized": float(remote / local),
            "bounds": [float(min(bounds)), float(max(bounds))],
        }

    return {
        "lags": len(c),
        "selected": report(18 / b, c**2),
        "lower_frequency": report(6 / b, c**2),
        "no_temporal_phase": report(18 / b, c.real**2),
        "unsquared": report(18 / b, c),
    }


def make():
    data = json.loads(DATA.read_bytes())
    return {
        "input_sha256": digest(DATA),
        "scope": "Upper bound for identical homogeneous isotropic scalar instruments with stationary positive spatial covariance. Separate controls and continuum calculation.",
        "certificate": certificate(),
        "upper_test_frequency": continuum(Q(9, 2)),
        "control_frequency": continuum(Q(3, 2)),
        "panels": {k: read(v, data["digits"]) for k, v in data["panels"].items()},
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
