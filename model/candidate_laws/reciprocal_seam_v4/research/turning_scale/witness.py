"""Certify a phase-independent rotation constraint from single-stock comparisons."""

from math import cos, pi, sin, sqrt

import numpy as np

from ..two_lane import counts
from . import frame, locality

STEPS = np.vstack((np.zeros((1, 3), dtype=int), np.eye(3, dtype=int), -np.eye(3, dtype=int)))


def sample(u, rng):
    """Compare each output against a parked copy of the indicated basis seat."""
    return [[[counts.draw(rng, (1+z.real)/2), counts.draw(rng, (1+z.imag)/2)] for z in row]
            for row in u]


def matrix(record):
    a = np.array([[(2*counts.frequency(x)-1)+1j*(2*counts.frequency(y)-1)
                   for x, y in row] for row in record])
    if a.shape != (4, 4):
        raise ValueError("Missing seat or launch")
    return a


def records(rng, *, scalar=False, spread=False):
    data = []
    for k in STEPS:
        phase = np.vdot(frame.DONOR, frame.DONOR)*np.exp(7j*frame.G)
        pulse = phase*frame.flight(k, 1, scalar=scalar)
        routes = []
        for u in frame.RIGHT[:2]:
            target = frame.rotation(u) @ k
            rotated = phase*frame.flight(target, 1, scalar=scalar)
            turn = locality.alternative(u, k) if spread else u
            routes.append([sample(rotated @ turn, rng), sample(turn @ pulse, rng)])
        data.append(dict(free=sample(pulse, rng), orders=routes))
    return data


def reference(k):
    """One explicit comparison family. Its empirical discrepancy is charged in full."""
    m = 1j*frame.LEFT[0]
    gain = pi/8
    if not any(k):
        return cos(gain)*frame.I-1j*sin(gain)*m
    a = frame.AXES[np.flatnonzero(k)[0]]*sum(k)
    return (cos(sqrt(3)*gain)*frame.I
            -1j*sin(sqrt(3)*gain)/sqrt(3)*(m+frame.B+a))


def bound(data):
    """Return a bound on the anticommutator of any two admissible unitary lifts."""
    # A matrix has 16 complex entries, each from two independent marginal counts.
    radius = 8*sqrt(2)*counts.ERROR
    mismatch = []
    for k, item in zip(STEPS, data, strict=True):
        mismatch.append(float(np.linalg.norm(matrix(item["free"])-reference(k)))+radius)
    gain = pi/8
    c = sin(sqrt(3)*gain)/sqrt(3)
    gap = 2*sqrt(min(sin(gain)**2/3, 3*c*c, 2*c*c))
    distances = []
    for j in range(2):
        residuals = []
        for item in data:
            u, v = map(matrix, item["orders"][j])
            residuals.append(float(np.linalg.norm(u-v))+2*radius+2*max(mismatch))
        distances.append(sqrt(sum(x*x for x in residuals))/gap)
    return dict(reference=max(mismatch), gap=gap, residuals=distances,
                anticommutator=2*sum(distances))
