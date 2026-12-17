"""Two descriptions of a free scalar diamond, tested on continuum probes only.

The first inverse uses two channels on the timelike equator of a cylinder.
The second uses the characteristic data of a wave at spherical light fronts.
"""

import json
from math import comb, pi

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.special import eval_chebyu, eval_gegenbauer


def radial(n, ell, latitude):
    """Extend one measured coefficient, even from its value, odd from its slope."""
    if not 0 <= ell <= n:
        raise ValueError("Angular degree")
    m = n - ell
    j = m // 2
    leading = (-1) ** j * (
        comb(j + ell, j) if m % 2 == 0 else 2 * (ell + 1) * comb(j + ell + 1, j)
    )
    return (
        np.cos(latitude) ** ell * eval_gegenbauer(m, ell + 1, np.sin(latitude))
    ) / leading


def sphere_spectrum(n, angles, pairs):
    # Only two equatorial readings, projected onto the observed angular modes.
    u, weight = leggauss(n + 2)
    P = legvander(u, n)
    A = eval_chebyu(n, u)
    B = 2 * eval_gegenbauer(n - 1, 2, u) if n else np.zeros_like(u)
    coeff = (np.stack([A, B]) * weight) @ P * (np.arange(n + 1) + 0.5)
    basis = legvander(np.asarray(angles), n)
    degrees = np.arange(n + 1)
    kind = (n - degrees) % 2
    leakage = abs(coeff[1 - kind, degrees]).max()
    worst = lost = 0.0
    for x, y in pairs:
        values = np.array([radial(n, l, x) * radial(n, l, y) for l in degrees])
        read = values * coeff[kind, degrees]
        pred = basis @ read
        mirrored = basis @ (read * (1 - kind))
        # Open the volume comparison last, via the S^3 addition theorem.
        dot = np.sin(x) * np.sin(y) + np.cos(x) * np.cos(y) * np.asarray(angles)
        actual = eval_chebyu(n, dot)
        worst = max(worst, float(abs(pred - actual).max()))
        lost = max(lost, float(abs(mirrored - actual).max()))
    return max(worst, float(leakage)), lost


def roots(n):
    # Real readings at equally spaced times over a half-period.
    # Positive and negative frequencies have one parity per channel.
    m = 2 * n + 3
    t = np.arange(m) * pi / m
    error = 0.0
    for start in (1, 2):
        k = np.arange(start, n + 2, 2)
        omega = np.r_[k, -k]
        V = np.exp(1j * np.outer(t, omega))
        error = max(error, float(abs(V.conj().T @ V / m - np.eye(len(omega))).max()))
    return error


def bearings(order):
    c, w = leggauss(order)
    s = np.sqrt(1 - c * c)
    phi = np.arange(2 * order) * pi / order
    n = np.stack(
        np.broadcast_arrays(
            s[:, None] * np.cos(phi), s[:, None] * np.sin(phi), c[:, None]
        ),
        axis=-1,
    )
    return n.reshape(-1, 3), np.repeat(w / (4 * order), 2 * order)


def lightcut(age, x, directions, radius):
    d = np.linalg.norm(x)
    if d >= min(age, 2 * radius - age):
        raise ValueError("Outside the open comparison diamond")
    beta = age - directions @ x
    return (age**2 - d**2) / (2 * beta), beta


def locate(directions, marks):
    design = np.column_stack((np.ones(len(marks)), -directions))
    if np.linalg.matrix_rank(design) != 4 or np.min(marks) <= 0:
        raise ValueError("Need four independent bearings and positive marks")
    a, *b = np.linalg.lstsq(design, 1 / marks, rcond=None)[0]
    b = np.array(b)
    if a <= np.linalg.norm(b):
        raise ValueError("No timelike event")
    return 2 * np.r_[a, b] / (a * a - b @ b)


def field(age, x, waves, freq, n, weight, radius):
    u, beta = lightcut(age, x, n, radius)
    slope = (1 - n @ waves.T) * freq
    phase = u[:, None] * slope
    # Derivative of u times the field on the cone. The interval measure
    # weight is normalized to one on the sphere.
    J = (1 - 1j * phase) * np.exp(-1j * phase)
    y = (weight * 2 * u / beta) @ J
    without = (weight * 2 * u / beta) @ np.exp(-1j * phase)
    return y, without


def common_origin(pairs, sum_error=0.0):
    """Two antipodal pairs expressed between the same two central reference cuts."""
    v = np.asarray(pairs)
    if v.shape != (2, 2) or sum_error < 0:
        raise ValueError("Two pairs and an absolute error on each sum")
    s, r = v.sum(axis=1), v.prod(axis=1)
    if abs(s[0] - s[1]) <= max(2 * sum_error, 1e-14):
        raise ValueError("Unresolved antipodal sums")
    p = (r[0] - r[1]) / (s[0] - s[1])
    q = r[0] - p * s[0]
    if p * p + q <= 0:
        raise ValueError("No positive common scale")
    x = np.sqrt(p * p + q) - p
    if x <= 0 or (v + x <= 0).any():
        raise ValueError("References must follow the apex")
    return float(x)


def uncalibrated(stops):
    # Use the bearing ratios of X,Y,Z,W from the chord comparison. All
    # the marks here are ideal optical inputs, independent of that survey.
    axes = np.diag([-1.0, -1.0, 1.0])
    oblique = np.array([-2 * np.sqrt(3.0), -2.0, -3.0]) / 5
    n = np.vstack([axes, -axes, oblique])
    offset = np.array([1.0, -0.01, 2.0, 0.3, 3.0, 0.2, 0.9])
    gain = np.array([2.0, 4.0, 0.75, 0.5, 1.5, 3.0, 0.85])
    start, scale = 0.2, 0.45
    z0 = offset + gain * start
    z1 = offset + gain * (start + scale)
    raw = np.stack([offset + gain * lightcut(t, xyz, n, 1.0)[0] for t, *xyz in stops])
    d = (raw - z0) / (z1 - z0)
    first = d[0, [[0, 3], [1, 4]]]
    x = common_origin(first)
    # First two pairs set the origin once. One more positive direction
    # fixes the third coordinate. Hold back -Z and the oblique bearing.
    pred = []
    errors = []
    for row, event in zip(d, stops, strict=True):
        target = locate(n[[0, 1, 2, 3]], row[[0, 1, 2, 3]] + x)
        errors.append(max(abs(target * scale - event)))
        t, *pos = target
        pred.append((t * t - np.dot(pos, pos)) / (2 * (t - n[5:] @ pos)) - x)
    bad = raw[:, 5:].copy()
    bad[-1, 1] += 0.03
    return {
        "two_reference_readings": [z0.tolist(), z1.tolist()],
        "raw_target_marks": raw.tolist(),
        "sum_separation": float(abs(np.diff(first.sum(axis=1))[0])),
        "origin_in_reference_units": x,
        "origin_error": float(abs(x - start / scale)),
        "event_error": float(max(errors)),
        "reserved_error": float(abs(np.array(pred) - d[:, 5:]).max()),
        "changed_delay_error": float(
            abs(np.array(pred) - (bad - z0[5:]) / (z1 - z0)[5:]).max()
        ),
    }


def diamond():
    R = 1.0
    rays = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)
    n, weight = bearings(48)
    turn = np.array([[0, 1, 0], [0, 0, -1], [-1, 0, 0]])
    # A second observer frame has different angular axes and units. Only
    # the four common sky directions fix the angular part of its frame.
    other = rays @ turn
    U, _, V = np.linalg.svd(rays.T @ other)
    map_to_second = U @ V
    waves = np.vstack([rays, np.eye(3)])
    freq = np.array([0.1, 1, 4, 8, 2, 5, 15])
    stops = np.array(
        [
            [0.42, -0.07, 0.09, 0.13],
            [0.72, 0.19, -0.15, 0.02],
            [1.00, -0.13, -0.08, 0.35],
            [1.36, -0.19, 0.22, 0.11],
            [1.67, 0.09, 0.04, -0.03],
        ]
    )
    stops[:, 1:] *= 0.45
    assert np.all(
        np.linalg.norm(np.diff(stops[:, 1:], axis=0), axis=1) < np.diff(stops[:, 0])
    )
    worst = lost = control = positive = closure = 0.0
    a, b = [], []
    for age, *x in stops:
        x = np.asarray(x)
        cuts, _ = lightcut(age, x, rays, R)
        event = locate(rays, cuts)
        # B measures duration in different units by a shared baseline,
        # and uses a different set of four directions.
        rays2 = -rays @ turn
        compares, _ = lightcut(age, x, -rays, R)
        event2 = locate(rays2, 1.75 * compares) / 1.75
        a.append(event)
        b.append(np.r_[event2[0], event2[1:] @ map_to_second.T])
        predicted, _ = lightcut(event[0], event[1:], n, R)
        actual, _ = lightcut(age, x, n, R)
        closure = max(closure, float(abs(predicted - actual).max()))
        measured, bad = field(age, x, waves, freq, n, weight, R)
        target = np.exp(-1j * freq * (age - waves @ x))
        worst = max(worst, float(abs(measured - target).max()))
        lost = max(lost, float(abs(bad - target).max()))
        # Reverse one bearing label without moving its record.
        wrong = locate(rays, cuts[[1, 0, 2, 3]])
        wrongcuts, _ = lightcut(wrong[0], wrong[1:], n, R)
        control = max(control, float(abs(wrongcuts - actual).max()))
        positive = max(positive, float(abs(event - np.r_[age, x]).max()))

    def speed(z):
        delta = np.diff(z, axis=0)
        return delta[:, 1:] / delta[:, :1]

    return {
        "events": stops.tolist(),
        "affine_instruments": uncalibrated(stops),
        "reserved_marks_per_event": len(n),
        "event_error": positive,
        "reserved_cut_error": closure,
        "wrong_bearing_error": control,
        "transformed_position_time_error": float(abs(np.array(a) - np.array(b)).max()),
        "transformed_secant_velocity_error": float(abs(speed(a) - speed(b)).max()),
        "plane_wave_tests": len(stops) * len(waves),
        "wave_error": worst,
        "missing_derivative_error": lost,
    }


def make():
    N = 24
    angles = np.linspace(-0.98, 0.98, 25)
    pairs = [(0.34, 0.71), (0.34, -0.71), (-0.84, 0.25), (0.10, 0), (0.87, -0.61)]
    results = [sphere_spectrum(n, angles, pairs) for n in range(N + 1)]
    return {
        "scope": "Numerical checks of continuum formulae. No archived events or simulated substrate measurements.",
        "cylinder": {
            "degree_cut": N,
            "independent_positive_modes": sum(k * k for k in range(1, N + 2)),
            "paired_tests": len(results) * len(angles) * len(pairs),
            "worst_spectral_error_in_4pi_squared_units": max(x[0] for x in results),
            "missing_odd_error": max(x[1] for x in results),
            "half_period_orthogonality_error": roots(N),
        },
        "diamond": diamond(),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
