"""Recover the radial vacuum parameters and predict an unused flight interval."""

from math import sqrt
import json

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad


def minimum(poly):
    """Stationary point with positive second derivative. Avoid cancellation near zero mass."""
    c, b, a = poly.deriv().coef
    disc = b * b - 4 * a * c
    if disc <= 0 or (a == 0 and b <= 0):
        return None
    return -2 * c / (b + sqrt(disc)) if b >= 0 else (sqrt(disc) - b) / (2 * a)


def positive(poly, high):
    end = minimum(poly)
    return min(poly(0), poly(high)) > 0 and (
        end is None or end <= 0 or end >= high or poly(end) > 0
    )


def solve(widths, times):
    """The clock is on the first plate. Work widths have one unknown common gain."""
    if len(widths) != 5 or len(times) != 4 or min(*widths, *times) <= 0:
        raise ValueError("Five work widths and four timings required")
    v = np.cumsum([0, *widths], dtype=float)
    v /= v[4]
    if not np.all(np.isfinite(v)) or not np.all(np.isfinite(times)):
        raise ValueError("Nonfinite input")
    gauss, w = np.polynomial.legendre.leggauss(48)
    h = (v[1:5] - v[:4])[:, None] / 2
    y = v[:4, None] + h * (1 + gauss)
    powers = y[:, :, None] ** np.arange(4)

    def system(c):
        rate = powers @ c
        res = (h * w / rate).sum(axis=1) - times
        jac = -((h * w / rate**2)[:, :, None] * powers).sum(axis=1)
        return res, jac

    coeff = np.array([1 / sum(times), 0.0, 0.0, 0.0])
    for _ in range(50):
        res, jac = system(coeff)
        err = max(abs(res / times))
        if err < 5e-14:
            break
        step = np.linalg.solve(jac, -res)
        for j in range(45):
            nxt = coeff + step * (0.5**j)
            if positive(Polynomial(nxt), 1) and max(abs(system(nxt)[0] / times)) < err:
                coeff = nxt
                break
        else:
            raise ValueError("No positive Newton step")
    else:
        raise ValueError("Unresolved inverse")
    p = Polynomial(coeff)

    def elapsed(a, b):
        return quad(lambda x: 1 / p(x), a, b, epsabs=1e-12, epsrel=1e-12)[0]

    if not positive(p, v[-1]) or any(
        abs(elapsed(v[i], v[i + 1]) / t - 1) > 1e-10 for i, t in enumerate(times)
    ):
        raise ValueError("Unverified polynomial or static domain")
    end = minimum(p)
    if end is None or end <= v[-1] or abs(p.deriv()(end)) > 1e-8 * max(abs(coeff)):
        raise ValueError("No resolved outward inverse-radius origin")
    b = p.deriv(2)(end) / 2
    q = sqrt(p(0) / (b * end**2))
    return dict(
        Lambda=-3 * p(end) * p(0) / end**2,
        mass=coeff[3] / (2 * b * b * q),
        radius=1 / sqrt(b * p(0)),
        next_time=elapsed(v[4], v[5]),
    )


def example(mass, curvature, gain, tick=1.0):
    """Independent forward integrals in areal radius. The last wait is held back."""
    radii = [2.0, 2.7, 3.6, 5.0, 6.3, 7.5]

    def f(r):
        return 1 - 2 * mass / r - curvature * r * r / 3

    q = sqrt(f(radii[0]))
    widths = [gain * (1 / a - 1 / b) / q for a, b in zip(radii, radii[1:])]
    times = [
        q / tick * quad(lambda r: 1 / f(r), a, b, epsabs=1e-13, epsrel=1e-13)[0]
        for a, b in zip(radii, radii[1:])
    ]
    answer = solve(widths, times[:4])
    truth = dict(
        Lambda=curvature * tick * tick,
        mass=mass / tick,
        radius=radii[0] / tick,
        next_time=times[4],
    )
    assert max(abs(truth[k] - v) for k, v in answer.items()) < 1e-8, (answer, truth)

    def printed(data):
        return {k: round(float(v), 8) + 0.0 for k, v in data.items()}

    return dict(
        times=[round(t, 12) for t in times[:4]],
        widths=[round(z, 12) for z in widths],
        expected=printed(truth),
        recovered=printed(answer),
    )


def controls():
    return [
        example(*args)
        for args in (
            (0.0, 0.0, 1.0),
            (0.0, 0.02, 7.0),
            (0.4, 0.02, 0.5),
            (0.2, -0.03, 1.5),
            (-0.1, 0.01, 8.0, 1.25),
        )
    ]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the checks")
    print(json.dumps(controls(), indent=2))
