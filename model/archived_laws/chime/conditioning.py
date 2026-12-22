"""Filter the actual weak records. Independent of the local circuit sampler."""

import numpy as np

from .memory import H, chart, impulse, settings


def modes(log):
    edges, area, _, _ = chart(log)
    B = np.zeros((len(edges), len(area)))
    B[np.arange(len(B)), edges[:, 0]] = 1
    B[np.arange(len(B)), edges[:, 1]] = -1
    B /= np.sqrt(area)
    k, V = np.linalg.eigh(B.T @ B)
    assert abs(k[0]) < 1e-10 and k[1] > 0 and k[-1] < 9.0000001
    return k[1:], V[:, 1:], B


def condition(log, tape, basis):
    """Condition each 2x2 block using the measured innovations alone.

    The constant shift is unobserved by every seam. Rate records in its direction
    are omitted from this analysis. The decoder uses the physical incidence matrix
    recovered from both ends of each contact, never a continuum chart.
    """
    k, V, B = basis
    s, m = settings(log["level"])
    # eigenchannels of B B^t with sensitivity sqrt(k)
    work = B @ V / np.sqrt(k)
    y = tape["edge"] @ work
    v = tape["rate"] @ V
    a, b, c = np.ones_like(k) / 2, np.ones_like(k) / 2, np.zeros_like(k)
    x = np.zeros_like(k)
    p = impulse(log) @ V
    white = []
    for r in range(m):
        for half in range(2):
            S = a * k + 1 / s
            e = y[r, half] - np.sqrt(k) * x
            white.append(e / np.sqrt(S))
            x, p = x + a * np.sqrt(k) * e / S, p + c * np.sqrt(k) * e / S
            a, b, c = (
                a - a * a * k / S,
                b - c * c * k / S + s * k / 4,
                c - a * c * k / S,
            )
            d = H * k / 2
            p -= d * x
            b, c = b - 2 * d * c + d * d * a, c - d * a
            if half == 0:
                S = b + 1 / (2 * s)
                e = v[r] - p
                white.append(e / np.sqrt(S))
                x, p = x + c * e / S, p + b * e / S
                a, b, c = a - c * c / S + s / 2, b - b * b / S, c - b * c / S
                x += H * p
                a, c = a + 2 * H * c + H * H * b, c + H * b
    err = np.max(abs(a * b - c * c - 0.25))
    assert err < 1e-9
    return (x, p), (a, b, c), np.array(white)


def check_width(log, basis, cov):
    k, _, _ = basis
    a, b, c = cov
    s, m = settings(log["level"])
    z = s + 1j * H
    w = np.sqrt(k * (1 - H**2 * k / 4))
    W = np.sqrt(k * (1 + z * z * k / 4))
    r = (1 - W) / (1 + W) * np.exp(-4 * m * np.arcsinh(z * np.sqrt(k) / 2))
    X = W * (1 + r) / (1 - r)
    err = max(np.max(abs(1 / (2 * a) - X.real)), np.max(abs(-c / a - X.imag)))
    assert err < 1e-9
    eps = np.max(abs((X - w) / (X + w)))
    return dict(
        rounds=m,
        strength=s,
        positive_modes=len(k),
        pulse_gram_bound=float(k[-1]),
        width_error=float(err),
        relative_covariance_bound=float(2 * eps / (1 - eps)),
        excess_energy_per_mode=float(np.mean((w * w * a + b - w) / 2)),
        gap_angular_per_round=float(2 * np.arcsin(H * np.sqrt(k[0]) / 2)),
        response_min_speed_ratio=float(
            np.arcsin(H * np.sqrt(k[0]) / 2) / (H * np.sqrt(k[0]) / 2)
        ),
    )


def release(x, p, k, lag):
    for step in range(lag):
        p = p - H * k * x / 2
        x = x + H * p
        p = p - H * k * x / 2
    return x
