"""Finite position and displacement measurements on the matched-return guide."""

import math

import numpy as np
from scipy.optimize import brentq

from model.experiments.mamenas_visser_family_measurements.rest_mass.__main__ import (
    returning_wave,
)

LENGTH = 2**16
TIME = 2**12
SHOTS = 2**38
PILOTS = 2**22
WINDINGS = tuple(2**k for k in range(11))
# Signed means and conditional quadratures for every bank, station, mesh and control.
COMPARISONS = 2**16
LOG = math.log(2 * COMPARISONS / 0.01)
RIGHT = np.array([1, 1]) / np.sqrt(2)


def radius(n):
    if n <= 0:
        raise ArithmeticError("No returned detections")
    return np.sqrt(2 * LOG / n)


def pilot(winding, sites, rng):
    """Resolve the wave's signed translation eigenvalue modulo all spatial addresses."""
    raw = []
    code = 0
    for bits in range(1, sites.bit_length()):
        period = 2**bits
        phase = np.exp(2j * np.pi * winding / period)
        pos = rng.binomial(
            PILOTS, np.clip((1 + np.array([phase.real, phase.imag])) / 2, 0, 1)
        )
        observed = 2 * pos / PILOTS - 1
        z = complex(*observed)
        ref = np.exp(2j * np.pi * code / period)
        signal = (z * ref.conjugate()).real
        if abs(signal) <= np.sqrt(2) * radius(PILOTS):
            raise ArithmeticError(
                "Translation parity failed the joint confidence bound"
            )
        if signal < 0:
            code += period // 2
        raw.append(pos.tolist())
    return {"decoded": code if code < sites // 2 else code - sites, "positive_XY": raw}


def source_mode(coin, q, routed):
    matrix = returning_wave(coin, q, routed)
    values, vectors = np.linalg.eig(matrix)
    spin = vectors[:, np.argmin(np.angle(values))]
    spin *= np.exp(-1j * np.angle(spin[np.argmax(abs(spin))]))
    return matrix, spin


def draw(prob, survive, rng):
    prob = np.asarray(prob, dtype=float)
    if min(prob) < -1e-9 or abs(sum(prob) - 1) > 2e-8:
        raise ArithmeticError("Incomplete spatial outcomes")
    prob = np.maximum(0, prob)
    p = np.r_[survive * prob / sum(prob), 1 - survive]
    return rng.multinomial(SHOTS, p).tolist()


def position_bins(spin_lo, spin_hi, sites):
    # Finite geometric sum over the sites in each quarter of the ring.
    factor = np.sin(np.pi / 4) / (sites * np.sin(np.pi / sites))
    origin = np.pi / 4 - np.pi / sites
    cross = np.vdot(spin_lo, spin_hi)
    return 0.25 + factor * (cross * np.exp(1j * origin) * (1j ** np.arange(4))).real


def grating_phase(row):
    c0, c1, c2, c3, _ = row
    n = c0 + c1 + c2 + c3
    z = complex(c0 - c2, c3 - c1) / n
    bound = np.sqrt(2) * radius(n)
    if abs(z) <= bound:
        raise ArithmeticError("The spatial grating is unresolved")
    return z, np.arcsin(bound / abs(z))


def run_sign(z, mesh, winding, sign, rng, routed=True):
    size = mesh * LENGTH
    qs = 2 * np.pi * np.array(sorted([sign * winding, sign * (winding + 1)])) / size
    coin = np.diag([z, z.conjugate()]) / abs(z)
    modes = [source_mode(coin, q, True) for q in qs]
    if not routed:
        modes = [
            (returning_wave(coin, q, False), u)
            for q, (_, u) in zip(qs, modes, strict=True)
        ]
    spin = modes[0 if sign == 1 else 1][1]
    if routed:
        right = abs(np.vdot(RIGHT, coin @ spin)) ** 2
        displacement = [1 - right, 0, right]
    else:
        displacement = [0, 1, 0]
    steps = TIME * mesh
    initial = position_bins(*(u for _, u in modes), size)
    evolved = [np.linalg.matrix_power(m, steps // 2) @ u for m, u in modes]
    final = position_bins(*evolved, size)
    return {
        "winding_pair": [sign * winding, sign * (winding + 1)],
        "left_stay_right_refused": draw(displacement, min(1.0, abs(z) ** 4), rng),
        "at_launch_quadrants_refused": draw(initial, 1, rng),
        "at_stop_quadrants_refused": draw(final, min(1.0, abs(z) ** (2 * steps)), rng),
    }


def speed(record, sign, meter):
    if meter == "current":
        left, stay, right, _ = record["left_stay_right_refused"]
        n = left + stay + right
        return sign * (right - left) / n, radius(n)
    first, e0 = grating_phase(record["at_launch_quadrants_refused"])
    last, e1 = grating_phase(record["at_stop_quadrants_refused"])
    scale = TIME * 2 * np.pi / LENGTH
    value = -np.angle(last * first.conjugate())
    if abs(value) > scale + e0 + e1 or scale + e0 + e1 >= np.pi:
        raise ArithmeticError("Inconsistent or aliased transit direction")
    return sign * value / scale, (e0 + e1) / scale


def bidirectional(records, meter):
    pairs = [speed(records[str(sign)], sign, meter) for sign in (-1, 1)]
    v = (pairs[0][0] + pairs[1][0]) / 2
    eps = (pairs[0][1] + pairs[1][1]) / 2
    bias = (pairs[1][0] - pairs[0][0]) / 2
    return v, [v - eps, v + eps], [bias - eps, bias + eps]


def band_angle(q, gap):
    sine = np.hypot(np.sin(2 * gap), np.cos(2 * gap) * np.sin(2 * q))
    return np.arctan2(sine, np.cos(2 * gap) * np.cos(2 * q)) / 2


def read_mass(mesh, winding, v, meter):
    dq = 2 * np.pi / (mesh * LENGTH)
    q = winding * dq
    if not 0 < v < 1:
        raise ArithmeticError("Massive forward-velocity branch unresolved")
    if meter == "current":
        tangent = np.sin(2 * q) * np.sqrt(1 - v * v) / v
        gap = np.arctan(tangent) / 2
    else:

        def residual(g):
            return (band_angle(q + dq, g) - band_angle(q, g)) / dq - v

        gap = brentq(residual, 0, np.pi / 4, xtol=1e-17)
    return mesh * gap, mesh * np.tan(2 * gap) / 2
