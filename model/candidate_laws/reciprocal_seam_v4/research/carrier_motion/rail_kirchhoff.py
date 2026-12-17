"""Retarded spherical reconstruction from a cap of an optical de Sitter screen."""

import json
from functools import lru_cache
from math import cosh, pi, sinh

import numpy as np

# Four unit directions in one cap, all within 37 degrees of the north pole.
CAP = np.array([[0, 0, 1], [3 / 5, 0, 4 / 5], [0, 3 / 5, 4 / 5], [-3 / 5, 0, 4 / 5]])
L = 1.7
B = 1.1
FREQUENCIES = np.array([pi / B, 1.37 / L, 3.41 / L])
COEFFICIENTS = np.array([[1, 0, 0, 0], [0.4, -0.3, 0.5, 0.2], [-0.8, 0.2, 0.1, -0.4]])


def mode(radius):
    """Regular radial eigenfunction, L times its derivative, and second derivative."""
    q = radius / L
    v = FREQUENCIES * L
    if q == 0:
        return v, np.zeros_like(v), -v * (1 + v * v) / 3
    u = np.sin(v * q) / sinh(q)
    du = (v * np.cos(v * q) - cosh(q) * u) / sinh(q)
    ddu = -(1 + v * v) * u - 2 * cosh(q) / sinh(q) * du
    return u, du, ddu


def emit(radius, directions):
    """Independent regular monopoles and translated monopole derivatives."""
    f, g, h = mode(radius)
    mono, dip = COEFFICIENTS[:, 0], COEFFICIENTS[:, 1:]
    angular = directions @ dip.T
    return f * mono + angular * g, (g * mono + angular * h) / L


def fit(directions, trace):
    samples = np.column_stack([np.ones(len(directions)), directions])
    if np.linalg.matrix_rank(samples) < 4:
        raise ValueError("missing a degree-one angular component")
    return np.linalg.lstsq(samples, trace, rcond=None)[0]


@lru_cache(maxsize=6)
def quadrature(order):
    mu, weight = np.polynomial.legendre.leggauss(order)
    phi = np.arange(2 * order) * pi / order
    z = np.repeat(mu, len(phi))
    a = np.tile(phi, order)
    t = np.sqrt(1 - z * z)
    return np.column_stack([t * np.cos(a), t * np.sin(a), z]), np.repeat(
        weight / 2, len(phi)
    ) / len(phi)


def recover(point, date, frequencies, field, normal, order=64):
    """Only fitted boundary coefficients and the calibrated optical metric."""
    r = np.linalg.norm(point)
    if r >= B:
        raise ValueError("query must lie inside the screen")
    directions, weights = quadrature(order)
    c = (directions @ point) / r if r > 0 else np.zeros(len(directions))
    a, b = r / L, B / L
    z = cosh(a) * cosh(b) - sinh(a) * sinh(b) * c
    delay = L * np.arccosh(z)
    s = L * np.sqrt(z * z - 1)
    nd = L * (cosh(a) * sinh(b) - sinh(a) * cosh(b) * c) / s
    harmonics = np.column_stack([np.ones(len(c)), directions])
    value = harmonics @ field
    flux = harmonics @ normal
    retarded = np.exp(-1j * (date - delay[:, None]) * frequencies)
    integrand = (
        flux + nd[:, None] * (z[:, None] / s[:, None] - 1j * frequencies) * value
    )
    return (L * sinh(b)) ** 2 * ((weights / s) @ (integrand * retarded))


def bound(radius, field_error, derivative_error, normal_error, residual):
    """Uniform optical error for r <= radius, in the measured screen units."""
    if (
        not 0 <= radius < B
        or min(field_error, derivative_error, normal_error, residual) < 0
    ):
        raise ValueError("invalid interior or error bound")
    q = (B - radius) / L
    s = L * sinh(q)
    trace = (
        (L * sinh(B / L)) ** 2
        / s
        * (normal_error + derivative_error + cosh(q) * field_error / s)
    )
    return trace + L * L * (cosh((B + radius) / L) - 1) * residual


def make():
    data, flux = emit(B, CAP)
    field = fit(CAP, data)
    normal = fit(CAP, flux)
    assert abs(data[:, 0]).max() < 1e-14 and abs(flux[:, 0]).min() > 1
    queries = [
        np.array(v)
        for v in ((0, 0, 0), (0.3, 0, 0), (0.2, -0.4, 0.3), (-0.4, 0.2, -0.6))
    ]
    delta = 1e-5
    results = []
    for z in queries:
        r = np.linalg.norm(z)
        direction = z / r if r > 0 else np.array([0.0, 0.0, 1.0])
        date = 1.2 + float(z[0])
        expected = emit(r, direction)[0] * np.exp(-1j * date * FREQUENCIES)
        actual = recover(z, date, FREQUENCIES, field, normal)
        missing = recover(z, date, FREQUENCIES, field, normal * 0)
        coarser = recover(z, date, FREQUENCIES, field, normal, order=40)
        disturbed = normal.copy()
        disturbed[0, 0] += delta
        extra = recover(z, date, FREQUENCIES, field, disturbed)
        assert np.max(abs(expected - actual)) < 1e-10
        assert np.max(abs(coarser - actual)) < 1e-7
        assert abs(missing[0]) < 1e-12
        observed = float(abs(extra[0] - actual[0]))
        assert observed <= bound(r, 0, 0, delta, 0) + 1e-13
        results.append(
            {
                "point": z.tolist(),
                "date": date,
                "record_interval": [date - B - r, date - B + r],
                "invisible_mode_recovered_magnitude": float(abs(actual[0])),
                "invisible_without_normal": True,
                "flux_error_observed": observed,
                "roundoff_allowance": 1e-13,
                "flux_error_bound": float(bound(r, 0, 0, delta, 0)),
            }
        )
    frame = np.column_stack([np.ones(len(CAP)), CAP])
    return {
        "scope": "2b. Supplied free conformal scalar on a static de Sitter region. Two optical readings per cap direction. Complex numbers package independent real quadratures. No v4 law or field transfer assumed proved.",
        "radius": L,
        "screen_optical_depth": B,
        "cap": CAP.tolist(),
        "absolute_determinant": float(abs(np.linalg.det(frame))),
        "frequencies": FREQUENCIES.tolist(),
        "degree": 1,
        "checks": len(queries) * len(FREQUENCIES),
        "quadrature": "64 polar nodes, 128 azimuths. Absolute discrepancy from analytic solutions below 1e-10. Control at 40 by 80 below 1e-7.",
        "flux_perturbation": delta,
        "queries": results,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
