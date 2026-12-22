"""One angular prediction, two different optical continuations on the same cuts."""

import json
from math import pi
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.stats import chi2

from . import light, sky

CHI = 1e-6


def compare(y, fit, cov):
    white = np.linalg.solve(np.linalg.cholesky(cov), (y - fit).T)
    q = float(np.sum(white**2))
    n = y.size
    return dict(q=q, df=n, low=float(chi2.cdf(q, n)), high=float(chi2.sf(q, n)))


def slope(t):
    """Normalized derivative of a step of width one."""
    return 630 * (t * (1 - t)) ** 4 if 0 <= t <= 1 else 0.0


def coefficient(a):
    # Integrate b'(s)^2 / s, s in [a,2a].
    value, error = quad(
        lambda t: slope(t) ** 2 / (1 + t), 0, 1, epsabs=1e-13, epsrel=1e-13
    )
    if error > 1e-11:
        raise ValueError("quadrature")
    return value / a**2


def ray(a, h):
    """Integrate within the active shell for fixed h=χ|G|²; outside it z is linear."""

    def ode(s, y):
        z, v = y
        return v, -h * (slope(s / a - 1) / a) ** 2 / z

    result = solve_ivp(
        ode,
        (a, 2 * a),
        (a, 1.0),
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
        max_step=a / 32,
    )
    if not result.success or result.y[1].min() <= 0:
        raise ArithmeticError("unverified ray")
    z, v = result.y[:, -1]
    return dict(slope_loss=float(1 - v), end_radius=float(z + (1 - 2 * a) * v))


def bound(a, mean_power, peak_bound):
    J = coefficient(a)
    eps = CHI * J * peak_bound
    if eps >= 0.25:
        return dict(J=J, small=False, epsilon=eps)
    # For the first crossing z/s=1/2 the integrated loss would still be <1/2.
    # With z/s >= 1-2eps, bound the discrepancy from first-order response.
    nominal = CHI * J * mean_power
    return dict(
        J=J,
        small=True,
        epsilon=eps,
        mean_first_derivative=J * mean_power,
        mean_low=nominal,
        mean_high=nominal / (1 - 2 * eps),
        test_at_upper_envelope=ray(a, CHI * peak_bound),
    )


def inputs(info):
    z = sky.directions(info)
    a, b = sky.layout(info).pair.T
    keep, q, _ = sky.source(info)
    model = (q - (np.asarray(info["initial_loads"]) - 1)) @ z
    # Clamp just the one vacancy at its first selected address.
    neg = -(q < 0).astype(float) @ z
    control = model - neg + neg[0]
    cov = 3 * (z[a] - z[b]).T @ (z[a] - z[b])
    return keep, model, control, cov


def carriers(model, y, cov):
    """Minimum average absolute integrated current if endpoint flux is fixed.

    Use the same centred weights, error event and calibration as light.py.
    Each block of real harmonics has pointwise Euclidean norm one.
    """
    c = light.C
    b = light.centered(model * c)
    observation = light.contrast(b, y * c, c[:, None] * cov * c)
    weights = b * c
    envelope = float(
        (
            np.linalg.norm(weights[:, :3], axis=1)
            + np.linalg.norm(weights[:, 3:], axis=1)
        ).max()
    )
    if not envelope > 0:
        raise ValueError("no time contrast")
    lower = observation["lower"] / (envelope * 4 * pi * len(y))
    return dict(angular_ceiling=envelope, current_floor=lower, mass_term=lower / 2)


def report(panel):
    info, y, _ = sky.read(panel)
    keep, model, control, cov = inputs(info)
    # The vector harmonic addition bound is uniform over the whole continuous
    # sky and over convex interpolation between cuts.
    total = np.sum((model * light.C) ** 2, axis=1)
    peak = float(8 * max(total) / (4 * pi))
    mean = float(total.mean() / (4 * pi))
    moving = compare(y, model, cov)
    stationary = compare(y, control, cov)
    return dict(
        source=sky.run.booking.digest(sky.HERE / "observed" / (panel + "_sky.json")),
        first=int(keep[0]) + 1,
        last=int(keep[-1]) + 1,
        residual=moving,
        stationary_vacancy=stationary,
        log_ratio=(stationary["q"] - moving["q"]) / 2,
        carriers=carriers(model, y, cov),
        mean_power=mean,
        uniform_ceiling=peak,
        chi_example=CHI,
        inner=bound(0.25, mean, peak),
        outer=bound(0.5, mean, peak),
    )


if __name__ == "__main__":
    print(json.dumps({k: report(k) for k in sky.KEYS}, indent=1, allow_nan=False))
