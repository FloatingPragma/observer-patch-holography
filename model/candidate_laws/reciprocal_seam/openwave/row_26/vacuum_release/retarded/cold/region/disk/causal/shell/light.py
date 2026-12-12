"""External metric calibration only. Independent null shooting vs positive kernels."""

import argparse
from math import acos, asin, cos, log, pi, sin, sqrt
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
R = 12.0
B = 6.0
L = sqrt(R * R - B * B)
ANGLE = 2 * acos(B / R)
STEP = 2.0**-10


def constant(t):
    return 1.0, 0.0


def moving(t):
    return 1 + 0.6 * sin(0.65 * t + 0.4), 0.39 * cos(0.65 * t + 0.4)


def negative(t):
    m, d = moving(t)
    return -m, -d


def integrate(fun):
    return quad(fun, -L, L, epsabs=1e-13, epsrel=1e-13)[0]


def kernel(profile, start):
    """First variations on a single blank chord. No shooting data."""

    def mu(u):
        return profile(start + L + u)[0]

    def clock(u):
        d = B * B + u * u
        return (B * B + 2 * u * u) / d**1.5 - 1 / R

    def bearing(side):
        # side −1 at emission, +1 at reception
        def value(u):
            even = L * (B * B + 4 * u * u)
            odd = u * (B * B - 2 * u * u)
            return mu(u) * (even - side * odd) / (B * B + u * u) ** 2.5

        return B * L * mu(side * L) / R**3 + B * integrate(value) / (2 * L)

    return dict(
        clock=integrate(lambda u: mu(u) * clock(u)),
        emitter=bearing(-1),
        receiver=bearing(1),
        bend=B * L * (mu(-L) + mu(L)) / R**3
        + B * integrate(lambda u: mu(u) * (B * B + 4 * u * u) / (B * B + u * u) ** 2.5),
        log_frequency=-integrate(lambda u: profile(start + L + u)[1] * clock(u)),
    )


def shoot(profile, start, eps):
    """Exact equatorial null Hamiltonian, held endpoints at fixed angle and area."""

    def f(t, r):
        return 1 - 2 * eps * profile(t)[0] / r

    f0 = f(start, R)

    def arrives(s, y):
        return y[1] - R

    arrives.direction = 1
    arrives.terminal = True

    def integrate_leg(j):
        def ode(s, y):
            t, r, _, pt, pr, _ = y
            mu, dm = profile(t)
            lapse = 1 - 2 * eps * mu / r
            k = (pt / lapse) ** 2 + pr**2
            dt = -pt / lapse
            return [
                dt,
                lapse * pr,
                j / r**2,
                eps * dm * k / r,
                j**2 / r**3 - eps * mu * k / r**2,
                dt * sqrt(f(t, R)),
            ]

        # p_t = −1 at emission fixes only the affine normalization.
        pr = -sqrt(1 - f0 * j * j / R**2) / f0
        sol = solve_ivp(
            ode,
            (0, 3 * R),
            (start, R, 0.0, -1.0, pr, 0.0),
            method="DOP853",
            events=arrives,
            rtol=6e-14,
            atol=1e-14,
            max_step=0.7,
        )
        assert sol.status == 1 and len(sol.t_events[0]) == 1
        assert min(sol.y[1]) > B - 1
        return sol.y_events[0][0]

    j = brentq(lambda q: integrate_leg(q)[2] - ANGLE, B - 0.2, B + 0.2, xtol=2e-14)
    t, r, phi, pt, pr, elapsed = integrate_leg(j)
    f1 = f(t, r)
    assert abs(phi - ANGLE) < 1e-12
    assert abs(-(pt**2) / f1 + f1 * pr**2 + j * j / r**2) < 1e-12
    omega0, omega1 = 1 / sqrt(f0), -pt / sqrt(f1)
    a, b = asin(j / (R * omega0)), asin(j / (r * omega1))
    return t, dict(
        clock=elapsed,
        emitter=a,
        receiver=b,
        bend=a + b + phi - pi,
        log_frequency=log(omega1 / omega0),
    )


def join(out, back):
    return {
        **{"out_" + k: x for k, x in out.items()},
        **{"back_" + k: x for k, x in back.items()},
        "round_clock": out["clock"] + back["clock"],
    }


def observed(profile, eps):
    arrival, out = shoot(profile, 0.0, eps)
    # Prompt transponder. Find a new angular momentum for the return ray.
    _, back = shoot(profile, arrival, eps)
    return join(out, back)


def slope(profile, step):
    pos, neg = observed(profile, step), observed(profile, -step)
    return {k: (pos[k] - neg[k]) / (2 * step) for k in pos}


def compare(profile):
    prediction = join(kernel(profile, 0.0), kernel(profile, 2 * L))
    coarse = slope(profile, STEP)
    fine = slope(profile, STEP / 4)
    limit = {k: (16 * fine[k] - coarse[k]) / 15 for k in coarse}
    for k, y in prediction.items():
        assert abs(fine[k] - y) < 2e-6
        assert abs(limit[k] - y) < 3e-8
    return dict(kernel=prediction, coarse=coarse, fine=fine, extrapolated=limit)


def run():
    return dict(
        radius=R,
        impact=B,
        blank=observed(constant, 0.0),
        eps=STEP,
        constant=compare(constant),
        moving=compare(moving),
        negative=compare(negative),
    )


def verify(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            verify(x[k], y[k])
    else:
        np.testing.assert_allclose(x, y, rtol=1e-8, atol=5e-9)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run()
    if args.verify:
        verify(result, json.loads((HERE / "light.json").read_text()))
        print(
            "Verified rays, endpoint bearings, frequency ratios and proper echo clock."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
