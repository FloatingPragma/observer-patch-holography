"""Exact size and precision bound for a ball of conditional observations.

Use the pilot records and the calibrated station table only. No grid
of target coordinates goes into a detector or a new sampled receipt.
All squared norm bounds are checked over Q(sqrt(5)).
"""

import json
from math import exp

from sympy import Matrix, expand, eye, ones, radsimp, simplify, sqrt
from sympy import Rational as R

from . import focus_source as src
from . import joined_range as r
from .registration import digest

Q = sqrt(5) / 5
G = (1 + Q) * eye(3) - Q * ones(3)
RAD = R(1, 25)
STEP = R(1, 100)


def positive(value):
    """Determine sign by rational arithmetic without a decimal comparison."""
    x = expand(radsimp(value))
    b = x.coeff(sqrt(5))
    a = x - b * sqrt(5)
    assert a.is_Rational and b.is_Rational
    if b == 0 or a * b >= 0:
        return bool(a + b > 0)
    return bool((a * a - 5 * b * b) * a > 0)


def below(value, bound):
    assert positive(bound - value), (value, bound)
    return str(simplify(value))


def run():
    table = json.loads(r.PLAN.read_bytes())["surveys"][r.SIDES[0]]
    src.matrix()
    x = Matrix(table["centred_at_B"])
    for edge, (a, b) in table["squared"].items():
        i, j = map(r.NAMES.index, edge)
        u = x[i, :] - x[j, :]
        assert expand((u * G * u.T)[0] - a - Q * b) == 0
    t, _ = src.measure()
    inverse = 64 * Matrix((64 * t).astype(int).tolist()).inv()
    # For a row u of three oblique coefficients and its squared norm,
    # [1,u,|u|^2] times R gives the signed unit sum at the five stations.
    y = x.extract(src.ROWS, range(3))
    rows = ones(5, 1).row_join(y).row_join((y * G * y.T).diagonal().T)
    R0 = rows.inv().applyfunc(simplify)
    centre = Matrix([[4, 2, -1]]) * simplify(5 / (21 - 4 * Q))
    weights = (
        Matrix([[1]]).row_join(centre).row_join(centre * G * centre.T) * R0
    ).applyfunc(simplify)
    assert all(
        simplify(a - b) == 0
        for a, b in zip(
            weights,
            Matrix([[0, 1, 0, 0, 0]]) + 5 / (21 - 4 * Q) * Matrix([[4, -5, 2, 0, -1]]),
            strict=True,
        )
    )
    target = weights.T.col_join(weights[:, 1:].T).col_join(Matrix([0]))
    launch = (inverse * target).applyfunc(simplify)
    bounds = {"origin_launch_squared": below(launch.dot(launch), R(643, 100) ** 2)}
    # The map from coefficient increments to physical displacements
    # has Gram G. Trace J G^-1 J^T is the squared Frobenius norm of
    # the derivative with respect to orthonormal displacements.
    derivative = R0[1:4, :] + 2 * G * centre.T * R0[4, :]
    for name, part, j, linear, quadratic in (
        ("first", inverse[:, :5], 0, 38, 6),
        ("last", inverse[:, 5:9], 1, 31, 4),
    ):
        jac = (part * derivative[:, j:].T).applyfunc(simplify)
        curvature = part * R0[4, j:].T
        bounds[name + "_linear_squared"] = below(
            (jac * G.inv() * jac.T).trace(), linear**2
        )
        bounds[name + "_quadratic_squared"] = below(
            curvature.dot(curvature), quadratic**2
        )
    for row in x.tolist():
        delta = centre - Matrix([row])
        below((delta * G * delta.T)[0], R(391, 100) ** 2)
    height = sum(centre) - 1
    assert positive(height)
    bounds["separation_squared"] = str(simplify(height**2 * (1 - 2 * Q) / 3))
    assert positive(height**2 * (1 - 2 * Q) / 3 - R(56, 1000) ** 2)
    limit = R(643, 100) + 69 * RAD + 10 * RAD**2
    assert limit < R(93, 10)
    # The selected real total is one before normalization, |Q_A|^2=13/32.
    assert t[0, 0] == 13 / 32
    gain = 1 / (2 * R(13, 32) * limit**2)
    assert gain > R(14, 1000)
    assert R(391, 100) + RAD < 4
    # Includes the launch rounding bound, using signs of norm at most one.
    eps = R(61, 10**8)
    error = 16 * eps / (R(14, 1000) - eps)
    assert error < R(7, 10000)
    assert positive(R(4, 1000) ** 2 - 3 * error**2 / (1 - 2 * Q))
    assert 2 * R(4, 1000) < STEP and 3 * (2 * STEP) ** 2 < RAD**2
    readings = 5**6 * 2 * 2 * 5
    risk = 2 * readings * exp(-(2**47) * (6e-7 - 1e-10) ** 2)
    assert risk < 7e-17
    return {
        "manifest_sha256": json.loads(src.PILOT.read_bytes())["manifest_sha256"],
        "pilot_sha256": digest(src.PILOT),
        "ruler_sha256": digest(r.PLAN),
        "exact": bounds,
        "radius": str(RAD),
        "grid_spacing": str(STEP),
        "launch_norm_upper": str(limit),
        "D_idle_lower": str(gain),
        "station_error_upper": str(error),
        "resolvable_sites": 5**3,
        "ordered_endpoint_pairs": 5**6,
        "hypothetical_sign_means": readings,
        "conditional_grid_sampling_bound": risk,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
