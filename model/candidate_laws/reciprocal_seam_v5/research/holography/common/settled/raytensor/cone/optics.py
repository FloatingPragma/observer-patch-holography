"""Geometric control for the clock comparison, unrelated to any elapsed schedule.

Use unit de Sitter space as a hypothesis. Numerically follow successive outgoing
pencils at fixed emitted direction. Their area is proper screen area at reception
per solid angle at emission. The opposite convention requires a redshift factor.
Both the proper clocks and the endpoint matching are additional physical inputs.
This checks the proposed metric implication, without assigning a path to v5 homes.
The tip clock has unit derivative at u=0. At a fixed area radius R the receiver
changes coordinate r with the pulses. A label shift independent of u cancels in
N²+area, but an extra area-radius drift eps*d per pulse adds d/R² to H.
"""

import json
from math import pi, sqrt

import numpy as np

from .. import cross

RADII = (7 / 25, 8 / 17, 20 / 29, 4 / 5)
SIX = np.vstack((np.eye(3), -np.eye(3)))
ACCEPTED = 1 / (3 * pi)
# Energy component, spatial covector, multiplier, coordinate offset.
CASES = (
    (1.0, cross.RAY, 1.0, 0.0),
    (1.0, cross.MIX, ACCEPTED, 0.0),
    (1.0, cross.RAY, 0.0, 1 / 42),
    (1.7, (1.5, 0.8, 0), ACCEPTED, 1.7**2 / 42),
)


def map_chart(y, p, alpha, eps, offset):
    """Finite coordinate map and tangent map. V^i = -(B²(1-alpha)/7-offset)s y^i."""
    s, ds, _ = cross.graph(y)
    b = p @ y
    a = (1 - alpha) * b**2 / 7 - offset
    scale = 1 - eps * s * a
    gradient = -eps * (a * ds + s * (1 - alpha) * 2 * b * p / 7)
    return scale * y, scale * np.eye(4) + np.outer(y, gradient)


def metric(y, p, alpha, eps, offset):
    # Exact finite family. Only its first variation is under test.
    z, jac = map_chart(y, p, alpha, eps, offset)
    s, _, g = cross.graph(z)
    return np.exp(-2 * eps * alpha * s * (p @ z) ** 2 / 7) * (jac.T @ g @ jac)


def pencil(u, r, axis, case, eps):
    """Clock, radial and two angular tangents in the mixed chart.

    In the conformal representative the ambient straight rays are null.
    Invert the finite coordinate map including the motion of both ends,
    and differentiate with respect to both angles and both cone labels.
    """
    energy, b, alpha, offset = case
    p = np.r_[energy, b]
    f = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    f /= np.linalg.norm(f)
    tangent = np.stack([f, np.cross(axis, f)])
    delta = 1e-20j * np.eye(4)
    t, radius = u + delta[:, 0], r + delta[:, 1]
    omega = axis + delta[:, 2:] @ tangent
    target = np.column_stack(
        [np.sinh(t) + radius * np.cosh(t), radius[:, None] * omega]
    )
    y = target
    for _ in range(6):
        s = np.sqrt(1 + y[:, 0] ** 2 - np.sum(y[:, 1:] ** 2, axis=1))
        scale = 1 - eps * s * ((1 - alpha) * (y @ p) ** 2 / 7 - offset)
        y = target / scale[:, None]
    pos = y[0].real
    assert max(abs(map_chart(pos, p, alpha, eps, offset)[0] - target[0].real)) < 1e-13
    jac = y.imag / 1e-20
    h = jac @ metric(pos, p, alpha, eps, offset) @ jac.T
    # Radial generators lie in the null space on the whole cone cut.
    assert np.max(abs(h[1, 1:])) < 3e-13
    return h


def area(h):
    return sqrt(np.linalg.det(h[2:, 2:]))


def pair(radius, axis, case, eps, *, shift=0.0, drift=0.0, frozen=False):
    """Sum of squared proper rate and observed area per emitted solid angle."""
    axis = np.asarray(axis, float)
    assert abs(axis @ axis - 1) < 1e-13

    def endpoint(u):
        goal = radius + eps * (shift + drift * u)
        r = goal
        for _ in range(5):
            r *= goal / sqrt(area(pencil(u, r, axis, case, eps)))
        return r

    r = endpoint(0)
    h = pencil(0, r, axis, case, eps)
    assert abs(area(h) - (radius + eps * shift) ** 2) < 2e-13
    # Differentiate the solved endpoint trajectory, without using phi_u.
    dt = 0.00015
    speed = 0 if frozen else (endpoint(dt) - endpoint(-dt)) / (2 * dt)
    rec = np.array([1, speed, 0, 0])
    tip = pencil(0, 0, axis, case, eps)
    rate2 = (rec @ h @ rec) / tip[0, 0]
    assert rate2 > 0
    return float(rate2 + area(h))


def measured(radius, axis, case, eps=0.000125, **controls):
    plus = pair(radius, axis, case, eps, **controls)
    minus = pair(radius, axis, case, -eps, **controls)
    return (plus - minus) / (4 * eps * radius**2)


def prediction(radius, axis, case):
    e, b, alpha, _ = case
    c = e + np.dot(axis, b)
    return alpha / 7 * (2 * e * c - (1 - radius**2) * c**2)


def finite_secants():
    """Illustrate the ±1/36 secant error in this particular finite family only.

    The first variation alone gives no uniform finite-amplitude error bound.
    """
    result = {}
    for name, b in (("ray", cross.RAY), ("mixture", cross.MIX)):
        case = (1.0, b, ACCEPTED, 0.0)
        diff = []
        for r in RADII:
            obs = np.mean([measured(r, axis, case, 1 / 36) for axis in SIX])
            target = ACCEPTED / 7 * ((1 + r**2) - (1 - r**2) * np.dot(b, b) / 3)
            diff.append(float(obs - target))
        result[name] = diff
    return result


def summary():
    angular = []
    mean = []
    for case in CASES:
        e, b, alpha, _ = case
        for r in RADII:
            obs = [measured(r, axis, case) for axis in SIX]
            want = [prediction(r, axis, case) for axis in SIX]
            angular.extend(np.subtract(obs, want))
            average = alpha / 7 * ((1 + r**2) * e**2 - (1 - r**2) * np.dot(b, b) / 3)
            mean.append(np.mean(obs) - average)
    return {
        "directions": len(angular),
        "example_secant_minus_derivative": finite_secants(),
        "max_error": float(np.max(np.abs(angular))),
        "max_mean_error": float(np.max(np.abs(mean))),
        "ray_moving_and_coordinate_static": [
            measured(0.8, SIX[0], CASES[0], frozen=flag) for flag in (False, True)
        ],
    }


if __name__ == "__main__":
    print(json.dumps(summary(), indent=2))
