"""Sensitivity controls. All material and propagation here are synthetic."""

import argparse
import json
from math import asin, atan2, cos, hypot, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp

HERE = Path(__file__).resolve().parent
A, B = 8.0, 12.0
ANGLE = pi / 3


def forecast(density, radius, eta):
    """Integrate the rest contraction. Predict flight and bearing using the two exterior balances."""
    energy = quad(lambda r: 4 * pi * r * r * density, 0, radius)[0]
    m = energy / (4 * eta)

    def f(r):
        return 1 - 2 * m / r

    b = A * sin(ANGLE) / sqrt(f(A))

    def dphi(r):
        return b / (r * r * sqrt(1 - f(r) * (b / r) ** 2))

    def turn(r):
        return 1 - sqrt(f(r)) + m / (r * sqrt(f(r)))

    return dict(
        release_a=m / A**2,
        release_b=m / B**2,
        rate=sqrt(f(A) / f(B)),
        angle=quad(dphi, A, B)[0],
        bend=quad(lambda r: dphi(r) * turn(r), A, B)[0],
        arrival_angle=asin(b * sqrt(f(B)) / B),
        echo=2 * sqrt(f(A)) * quad(lambda r: 1 / f(r), A, B)[0],
    )


def acquire(spatial, temporal):
    """Independent readings in a conformally Euclidean radial chart.
    The ray solver knows only the two local ruler and clock functions."""

    def rho(r):
        return (r - spatial + sqrt(r * (r - 2 * spatial))) / 2

    def calibrate(u):
        z = spatial / (2 * u)
        H = (1 + z) ** 2
        dH = -2 * z * (1 + z) / u
        r = u * H
        N = sqrt(1 - 2 * temporal / r)
        dN = temporal * (H + u * dH) / (r * r * N)
        return H, dH, N, dN

    def release(r):
        # At rest the isotropic radial proper-time acceleration is -N'/(N H²).
        u = rho(r)
        H, dH, N, dN = calibrate(u)
        return (H + u * dH) * dN / (N * H**2)

    def ray(_, z):
        # Fermat equation in Cartesian coordinates, Euclidean arclength.
        x, y, theta = z
        u = hypot(x, y)
        H, dH, N, dN = calibrate(u)
        return (
            cos(theta),
            sin(theta),
            (dH / H - dN / N) * (-x * sin(theta) + y * cos(theta)) / u,
        )

    def finish(_, z):
        return hypot(*z[:2]) - rho(B)

    finish.terminal = True
    trace = solve_ivp(
        ray,
        (0, 40),
        (rho(A), 0, ANGLE),
        events=finish,
        rtol=2e-13,
        atol=2e-14,
        method="DOP853",
        max_step=0.2,
    )
    if not trace.success or len(trace.y_events[0]) != 1:
        raise ValueError("No ray")
    x, y, theta = trace.y_events[0][0]
    phi = atan2(y, x)

    def optical(u):
        H, _, N, _ = calibrate(u)
        return H / N

    NA, NB = calibrate(rho(A))[2], calibrate(rho(B))[2]
    return dict(
        release_a=release(A),
        release_b=release(B),
        rate=NA / NB,
        angle=phi,
        bend=theta - ANGLE,
        arrival_angle=theta - phi,
        echo=2 * NA * quad(optical, rho(A), rho(B))[0],
    )


def run():
    eta = log(2)
    radius = 2
    density = 3 * log(2) / (32 * pi)
    m = 0.25
    predicted = forecast(density, radius, eta)
    data = {
        k: acquire(s, t)
        for k, s, t in (
            ("balanced", m, m),
            ("flat_clock", m, 0),
            ("flat_space", 0, m),
            ("empty", 0, 0),
        )
    }

    def check(x, y):
        np.testing.assert_allclose(x, y, atol=3e-12, rtol=0)

    for k, value in predicted.items():
        check(value, data["balanced"][k])
    check(data["flat_clock"]["rate"], 1)
    check(data["flat_clock"]["release_a"], 0)
    check(data["flat_space"]["rate"], predicted["rate"])
    check(data["empty"]["bend"], 0)
    if not (
        0 < data["flat_space"]["bend"] < predicted["bend"]
        and 0 < data["flat_clock"]["bend"] < predicted["bend"]
    ):
        raise ValueError("Blind bearing control")
    # Constant-density interior: hydrostatic pressure and measured proper-energy excess.
    surface = sqrt(1 - 2 * m / radius)

    def X(r):
        return sqrt(1 - 2 * m * r * r / radius**3)

    proper = quad(lambda r: 4 * pi * r * r * density / X(r), 0, radius)[0]
    central = density * (1 - surface) / (3 * surface - 1)
    if not proper > 4 * eta * m or not central > 0:
        raise ValueError("Pressure or weighting control")
    return dict(
        radius=radius,
        eta=eta,
        density=density,
        central_pressure=central,
        proper_energy=proper,
        weighted_energy=4 * eta * m,
        forecast=predicted,
        held=data,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    path = HERE / "ball.json"
    result = run()
    if parser.parse_args().verify:

        def compare(a, b):
            if isinstance(a, dict):
                if a.keys() != b.keys():
                    raise ValueError("Changed keys")
                for k, v in a.items():
                    compare(v, b[k])
            else:
                np.testing.assert_allclose(a, b, atol=3e-12, rtol=0)

        compare(result, json.loads(path.read_text()))
    else:
        path.write_text(json.dumps(result, indent=2) + "\n")
    print(result["forecast"])
