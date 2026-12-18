"""Distinguish a tilted parity detector from a change of the generator."""

from dataclasses import dataclass
from math import sqrt

import numpy as np
from scipy.sparse.linalg import expm_multiply
from scipy.spatial.transform import Rotation

from ...reciprocal_seam_v6.geometry import build_wilson_dirac
from ..reader import Band
from .reader import infer, second_moment
from .source import Counts, generator


def observe(g, control, *, tilt=(0, 0, 0), step=0.03, turns=16, origin=0):
    """Evolve four launch states. Use superposition for a change of parity axis.

    Each trial uses the same axis at preparation and readout. Mix the two
    initial spin directions with equal probability. No receiver is omitted.
    """
    h = generator(build_wilson_dirac(g), control, "colour")
    return pulses(h, tilt=tilt, step=step, turns=turns, origin=origin)


def pulses(h, *, tilt, step, turns, origin, bisectors=True):
    """Clock times matter response, in clock, parity, home and spin order."""
    n = h.shape[0] // 8
    if h.shape != (8*n, 8*n):
        raise ValueError("Incompatible joint detector")
    if not 0 <= origin < n or step <= 0 or not 3 <= turns <= 64:
        raise ValueError("Invalid launch or detector setting")
    source = np.zeros((8*n, 4), complex)
    for i in range(4):
        source[2*n*(i // 2) + 2*origin + i % 2, i] = 1
    vectors = expm_multiply(-1j * step * h, source, start=0, stop=turns, num=turns+1)
    # gate, clock, final parity, receiver and spin, initial parity, initial spin
    states = vectors[1:].reshape(turns, 2, 2, 2*n, 2, 2)
    axes = Rotation.from_rotvec(tilt).as_matrix().T
    directions = list(axes)
    if bisectors:
        directions.extend((axes[i] + axes[j])/sqrt(2) for i, j in PAIRS)
    outcomes = []
    for x, y, z in directions:
        _, basis = np.linalg.eigh([[z, x - 1j*y], [x + 1j*y, -z]])
        amplitude = np.einsum("tcpnqs,q->tcpns", states, basis[:, 1])
        if np.max(abs(np.sum(abs(amplitude)**2, axis=(1, 2, 3)) - 1)) > 1e-10:
            raise ArithmeticError("Lost probability in the parity detector")
        flipped = np.einsum("tcpns,p->tcns", amplitude, basis[:, 0].conj())
        clock = np.sum(abs(amplitude[:, 1])**2, axis=(1, 2, 3)) / 2
        parity = np.sum(abs(flipped)**2, axis=(1, 2, 3)) / 2
        outcomes.append(Counts(tuple(map(float, clock)), tuple(map(float, parity))))
    return outcomes


PAIRS = ((0, 1), (0, 2), (1, 2))


@dataclass(frozen=True)
class Spectrum:
    normal: Band
    middle: Band
    largest: Band


def reconstruct(records, error=0.0):
    """Three mutually perpendicular axes followed by their positive bisectors."""
    if len(records) != 6 or len({len(r.clock) for r in records}) != 1:
        raise ValueError("Need six matched records")
    exposures = [infer(row, error).exposure for row in records]
    lo, hi = max(b.low for b in exposures), min(b.high for b in exposures)
    if lo > hi or lo <= 0:
        raise ValueError("Incompatible clock advances")
    powers = [second_moment(row.parity, error + 1e-12) for row in records]
    centre = np.zeros((3, 3))
    radius = np.zeros_like(centre)

    def put(i, j, band):
        centre[i, j] = centre[j, i] = sum(band) / 2
        radius[i, j] = radius[j, i] = (band.high - band.low) / 2

    for k, (i, j) in enumerate(PAIRS):
        other = 3 - i - j
        average = (powers[i] + powers[j]).scale(0.5)
        put(other, other, average - powers[other].scale(0.5))
        put(i, j, average - powers[3 + k])
    # Weyl's bound, using the largest absolute row sum of the error matrix.
    delta = float(np.max(radius.sum(axis=1))) + 1e-13
    values = np.linalg.eigvalsh(centre)
    if abs(values[0]) > delta:
        raise ValueError("The two-direction generator requires a null direction")
    return Spectrum(*(Band(sqrt(max(0, v - delta)) / hi, sqrt(v + delta) / lo)
                      for v in values))
