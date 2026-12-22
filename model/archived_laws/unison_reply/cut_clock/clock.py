"""Two analysers separate the charged block phase and the turn inside the triplet."""

from itertools import product
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm

from ...chime import ports

RHO = (3 + sqrt(5)) / 2
GAPS = np.array([RHO, RHO - 1])
PHASE = np.array([1, 1j, -1, -1j])
ANALYSERS = (2 * pi, pi)


def components():
    # The low frequency projector is the tangent projector of port axis 1.
    proj = (ports.H[1] + ports.H[ports.OPPOSITE[1]])[:3, :3]
    out = []
    for angle in ANALYSERS:
        u = expm(1j * angle * ports.H[5])
        trip = u[:3, :3]
        a = (trip @ (np.eye(3) - proj))[0, 0]
        b = (trip @ proj)[0, 0]
        c = -1j * u[3, 3]
        out.append((a, b, c))
    return np.array(out)


A, B, C = components().T
M = np.column_stack([A.conj() * C, B.conj() * C])
INVERSE = np.linalg.inv(M)
HALF = 2**-9


def theory(k, s, extra_turns=0, polarity=1, dephase=False):
    t = (k + 1 + extra_turns) * pi / 6
    phi = -s * polarity * k * 5 / 18
    a = A + B * np.exp(-1j * t)
    b = C * np.exp(1j * (phi - RHO * t))
    p = (abs(a) ** 2 + abs(b) ** 2)[:, None] / 4
    y = np.real(np.outer(a.conj() * b, PHASE)) / 2
    return p + (0 if dephase else 1) * y


def fringe(center):
    return center[..., 0] - center[..., 2] + 1j * (center[..., 3] - center[..., 1])


def real4(z):
    return np.stack([np.real(z), np.imag(z)], axis=-1).tolist()


def disk_radii():
    # Maxima of the norm of a linear image of a box occur at vertices.
    errors = 2 * HALF * np.array(list(product((-1, 1), repeat=4)))
    z = errors[:, ::2] + 1j * errors[:, 1::2]
    return np.max(np.abs(z @ INVERSE.T), axis=0)


def radius(z):
    # Conservative angular error of each disk, in radians.
    return np.arcsin(disk_radii() / abs(z))


def analyze(p, k):
    # Rows in increasing charge order, columns in decreasing analyser angle order.
    f = fringe(p)
    z = f @ INVERSE.T
    d = radius(z)
    # Exclude high-winding aliases separately. This is the low phase modulo 2π.
    turn = -np.angle(z[:, 0] * z[:, 1].conj())
    err_turn = d.sum(axis=1)
    phase = np.angle(z * z[1].conj())
    err_phase = d + d[1]
    even = np.angle(z[2] * z[0] * z[1].conj() ** 2)
    err_even = d[0] + d[2] + 2 * d[1]
    predicted = np.exp(
        -1j
        * ((k + 1) * pi / 6 * GAPS[None, :] + np.arange(-1, 2)[:, None] * 5 * k / 18)
    )
    return dict(
        phasors=real4(z),
        error_radii=disk_radii().tolist(),
        max_phasor_error=float(abs(z - predicted).max()),
        phase_errors=d.tolist(),
        turn=turn.tolist(),
        turn_error=err_turn.tolist(),
        shift=phase.tolist(),
        shift_error=err_phase.tolist(),
        even=even.tolist(),
        even_error=err_even.tolist(),
        common_turn_bound=float((abs(even[0]) + err_even[0]) / (2 * RHO)),
        near_time_domain=pi / (2 * RHO),
        one_frequency_residual=float(np.min(np.abs(z[:, 0] - z[:, 1]))),
        raw_even_max=float(abs((p[0] + p[2]) / 2 - p[1]).max()),
    )


def extrapolate(rows):
    # Linear extrapolation of an angle modulo one turn from two short waits.
    out = {}
    for name in ("turn", "shift"):
        two, three, eight = (rows[str(k)] for k in (2, 3, 8))
        forecast = 6 * np.array(three[name]) - 5 * np.array(two[name])
        error = np.abs(np.angle(np.exp(1j * (forecast - np.array(eight[name])))))
        bound = (
            6 * np.array(three[name + "_error"])
            + 5 * np.array(two[name + "_error"])
            + np.array(eight[name + "_error"])
        )
        out[name] = dict(
            predict=np.angle(np.exp(1j * forecast)).tolist(),
            miss=error.tolist(),
            bound=bound.tolist(),
        )
    return out
