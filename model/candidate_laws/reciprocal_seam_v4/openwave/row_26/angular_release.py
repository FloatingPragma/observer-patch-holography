"""Mean acceleration from an oblique light ray through a surveyed spherical band."""

import json
from math import atan2, cos, exp, log, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss

from . import release_count as c

OUT = Path(__file__).with_suffix(".json")
BANDS = c.BANDS[-2:]


def metric(x, t, kind):
    """Radial F,F', lapse and log-lapse derivative on four comparison charts."""
    f = 1 - x * x
    d = -2 * x
    if kind == "exterior":
        f -= 2 * t / x
        d += 2 * t / (x * x)
        return f, d, sqrt(f), d / (2 * f)
    if kind == "wave":
        p = 0.7 * cos(6 * x)
        n = 0.12 + sin(9 * x)
        return (
            f * exp(2 * t * p),
            (d - 8.4 * t * f * sin(6 * x)) * exp(2 * t * p),
            sqrt(f) * exp(t * n),
            d / (2 * f) + 9 * t * cos(9 * x),
        )
    if kind == "scale":
        return f, d, sqrt(f) * exp(t), d / (2 * f)
    if kind == "fixed":
        return f, d, sqrt(f), d / (2 * f)
    raise ValueError(kind)


def flight(u, v, s, t, kind):
    """Null Hamiltonian integration, using the accumulated angle as parameter."""
    if not 0 < u < v < 1 or not 0 < s < 1:
        raise ValueError("positive outward angle and ordered radii required")
    f0, _, e, _ = metric(u, t, kind)
    ell = u * s

    def rhs(_, point):
        x, p, _ = point
        f, d, n, log_slope = metric(x, t, kind)
        return (x * x / ell) * np.array(
            [
                f * p,
                -d * p * p / 2 - e * e * log_slope / (n * n) + ell * ell / x**3,
                e / (n * n),
            ]
        )

    def edge(_, point):
        return point[0] - v

    edge.terminal = True
    sol = solve_ivp(
        rhs,
        (0.0, 2.0),
        [u, sqrt((1 - s * s) / f0), 0.0],
        events=edge,
        method="DOP853",
        rtol=3e-13,
        atol=1e-14,
        max_step=0.02,
        dense_output=True,
    )
    if sol.status != 1 or np.min(sol.y[1]) <= 0:
        raise ValueError("ray must cross without turning")
    end = sol.t_events[0][0]

    def survey(phi):
        x, p, _ = sol.sol(phi)
        f = metric(x, t, kind)[0]
        return float(x), atan2(ell / x, sqrt(f) * p)

    return float(end), survey, float(sol.y_events[0][0, 2])


def record(end, survey, order, midpoint=False):
    if midpoint:
        x = (np.arange(order) + 0.5) / order
        w = np.full(order, 1 / order)
    else:
        x, w = leggauss(order)
        x, w = (1 + x) / 2, w / 2
    samples = [survey(y * end) for y in x]
    moment = end * (w @ np.array([a**3 * cos(b) for a, b in samples]))
    return dict(azimuth=end, arrival_sine=sin(survey(end)[1]), moment=float(moment))


def read(u, v, s, t, kind, order=32, midpoint=False):
    end, survey, delay = flight(u, v, s, t, kind)
    return dict(**record(end, survey, order, midpoint), flight=delay)


def changes(u, v, plus, minus, step):
    z = log(plus["arrival_sine"] / minus["arrival_sine"]) / (2 * step)
    k = log(plus["moment"] / minus["moment"]) / (2 * step)
    return dict(z=z, k=k, inward=c.mean(u, v, z, k))


def comparison(u, v, s, kind, step=1e-5):
    plus, minus = (read(u, v, s, t, kind) for t in (step, -step))
    return changes(u, v, plus, minus, step)


def twin(u, v, s, t):
    """Conformally scaled interior, same optical track, independent areal markers."""
    end, blank, _ = flight(u, v, s, 0, "fixed")

    def survey(angle):
        x, theta = blank(angle)
        bump = sin(np.pi * (x - u) / (v - u)) ** 4
        return x * exp(t * bump), theta

    return record(end, survey, 64)


def report():
    bands = []
    for u, v in BANDS:
        row = dict(radii=[u, v])
        row["sweeps"] = []
        for s in (1 / 3, 0.5):
            a = read(u, v, s, 0, "fixed")
            values = {
                key: comparison(u, v, s, key)
                for key in ("exterior", "fixed", "wave", "scale")
            }
            row["sweeps"].append(
                dict(
                    launch=s,
                    blank=a,
                    geometry=values,
                    midpoint_relative=[
                        abs(
                            read(u, v, s, 0, "fixed", j, True)["moment"] / a["moment"]
                            - 1
                        )
                        for j in (16, 32, 64)
                    ],
                )
            )
        step = 1e-5
        row["conformal"] = changes(
            u, v, twin(u, v, 0.5, step), twin(u, v, 0.5, -step), step
        )
        bands.append(row)
    return dict(
        scope="Conditional ray tracing on specified charts. Areal radii required independently of angles.",
        bands=bands,
        recorded_angular_change=None,
        measured_attraction=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
