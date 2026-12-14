"""A gain-free sky comparison and its conditional prediction on the six-holder exterior."""

import json
from math import asin, cos, log, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

OUT = Path(__file__).with_suffix(".json")
A, B, SINE = 1.5, 2.5, 0.5


def ratio(z):
    a, b, c, d = z
    return (a - b) * (c - d) / ((a - c) * (b - d))


def sky(last=7):
    # Four of the 3 x 6 supplied bearings, azimuths 0 and pi/3.
    z = np.repeat([-sqrt(3 / 5), 0], 2)
    p = np.tile([0, np.pi / 3], 2)
    p[3] = (last - 6) * np.pi / 3
    n = np.column_stack(
        [np.sqrt(1 - z * z) * np.cos(p), np.sqrt(1 - z * z) * np.sin(p), z]
    )
    return n


def observed(n, beta):
    x, y, z = n.T
    g = 1 / sqrt(1 - beta * beta)
    return (g * (x - beta) + 1j * y) / (g * (1 - beta * x) - z)


def cross(log_shape):
    # Apparent angular coordinates of an equal-arm cross on the far screen.
    w = np.exp(-log_shape)
    return np.array([w, -w, 1j, -1j])


def shell(q, a=A, b=B, sine=SINE):
    # Fixed local launch angle and fixed area radii. Outgoing regular rays only.
    if not (a > 3 * max(q, 0) and b > a and 0 < sine < 1):
        raise ValueError("need an outward pencil outside the photon sphere")
    impact = a * sine / sqrt(1 - 2 * q / a)
    derivative = a * sqrt(1 - sine * sine) / sqrt(1 - 2 * q / a)
    beta = asin(impact * sqrt(1 - 2 * q / b) / b)

    def radial(r):
        return 1 - (1 - 2 * q / r) * (impact / r) ** 2

    phi = quad(
        lambda r: impact / (r * r * sqrt(radial(r))), a, b, epsrel=1e-12, epsabs=1e-12
    )[0]
    dphi = quad(
        lambda r: derivative / (r * r * radial(r) ** 1.5),
        a,
        b,
        epsrel=1e-12,
        epsabs=1e-12,
    )[0]
    if not 0 < phi < np.pi:
        raise ValueError("crossed a focus")
    inside = b * cos(beta) * dphi
    across = b * sin(phi) / sine
    image = ratio(cross(log(inside / across)))
    return dict(
        image_ratio=[float(image.real), float(image.imag)],
        in_plane=inside,
        transverse=across,
        log_shape=log(inside / across),
        bend=phi + beta - asin(sine),
        log_clock=log((1 - 2 * q / b) / (1 - 2 * q / a)) / 2,
    )


def slopes(a=A, b=B, sine=SINE):
    u, v = sqrt(1 - sine * sine), sqrt(1 - (a * sine / b) ** 2)
    z = 1 / a - 1 / b
    bend = 2 * (v - u) / (a * sine)
    return dict(log_clock=z, bend=bend, log_shape=2 * z * (v - u) / (v + u))


def current_comparison():
    # Simulated order-three input used in the prepared Maxwell comparison.
    # Compute A's coefficients directly from the two transverse unit vectors.
    beta = 0.6
    z = np.repeat([-sqrt(3 / 5), 0, sqrt(3 / 5)], 6)
    w = np.repeat([5 / 9, 8 / 9, 5 / 9], 6) * np.pi / 3
    phi = np.tile(np.arange(6) * np.pi / 3, 3)
    coeff = np.column_stack(
        [beta * z * np.sin(phi), beta * np.cos(phi) - np.sqrt(1 - z**2)]
    )
    coeff *= np.sqrt(w[:, None] / (1 - beta**2)) / (4 * np.pi**1.5)
    raw = np.random.default_rng(17).normal(0, np.sqrt(6), (18, 2))
    labels = np.rint(raw * 256).astype(int)

    def project(seq):
        return float(np.sum(coeff * seq) / 256)

    return dict(
        records=labels.tolist(),
        direct=project(labels),
        rolled=project(np.roll(labels, 1, axis=0)),
        ring_shift=project(np.roll(labels.reshape(3, 6, 2), 1, axis=1).reshape(18, 2)),
        rounding_bound=float(abs(coeff).sum() / 512),
    )


def read():
    old = observed(sky(), 0.0)
    new = observed(sky(), 0.6)
    raw = [
        ratio(z) for z in (old, new, new + 0.01 * new.conj(), new + 0.01j * new.conj())
    ]
    oriented = [ratio(observed(sky(8), beta)) for beta in (0, 0.6)]
    d = slopes()
    return dict(
        current=current_comparison(),
        angular_calibration=dict(
            held_indices=[0, 1, 6, 8],
            handedness=[[float(z.real), float(z.imag)] for z in oriented],
            indices=[0, 1, 6, 7],
            beta=0.6,
            complex_ratios=[[float(z.real), float(z.imag)] for z in raw],
        ),
        receiver_comparison=dict(
            near=291,
            far=288,
            area_radii=[A, B],
            launch_sine=SINE,
            per_q=d,
            per_kappa_inner={k: 4 * x for k, x in d.items()},
            shape_per_log_clock=d["log_shape"] / d["log_clock"],
            synthetic=[dict(q=q, **shell(q)) for q in (0, 0.01, -0.01)],
        ),
        measured_shear=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
