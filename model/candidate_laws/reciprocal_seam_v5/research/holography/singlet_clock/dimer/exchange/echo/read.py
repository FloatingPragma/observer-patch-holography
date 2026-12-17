"""Infer durations from the sender counts and two pairs of link readings alone."""

from dataclasses import dataclass

import numpy as np

N = 2**36
MAX_BANKS = 1024
FAILURE = .005


@dataclass(frozen=True)
class Fringe:
    z: complex
    error: float

    @property
    def resolved(self):
        return abs(self.z) > self.error

    @property
    def angle_error(self):
        return np.arcsin(self.error/abs(self.z)) if self.resolved else np.pi


def fringe(counts, *, absorb=False, trials=N):
    x = np.asarray(counts)
    if x.ndim != 2 or x.shape[0] != 2 or x.shape[1] % 2 != 1 or x.shape[1] < 3:
        raise ValueError("Expected the two complete phase scans")
    if np.min(x) < 0 or np.max(x) > trials:
        raise ValueError("Invalid response totals")
    g = x.shape[1]
    k = (g-1)//2
    roots = np.exp(2j*np.pi*k*np.arange(g)/g)
    scale = 1 if absorb else 2
    z = ((x[0]-x[1]) @ roots)/(g*scale*trials)
    # Sum of squared weights in either quadrature is 1/(scale^2*g*trials).
    error = np.sqrt(np.log(4*MAX_BANKS/FAILURE)/(scale**2*g*trials))+1e-10
    return Fringe(z, error)


def work(pair):
    a, b = pair
    return (b*b-a*a)/18


def infer(a, b, reports):
    """Include every turn on the 0 to 90 interval. A zero work difference gives no date."""
    rate = (work(reports[1])-work(reports[0]))/6
    if not a.resolved or not b.resolved:
        return [(0., 90.)]
    theta = np.angle(a.z*b.z.conjugate())
    bound = a.angle_error + b.angle_error
    if not rate:
        return [(0., 90.)] if abs(theta) <= bound else []
    turns = int(np.ceil(90*abs(rate)/(2*np.pi)))+2
    windows = []
    for m in range(-turns, turns+1):
        centre = (theta+2*np.pi*m)/rate
        lo, hi = max(0., centre-bound/abs(rate)), min(90., centre+bound/abs(rate))
        if lo <= hi:
            windows.append((lo, hi))
    return sorted(windows)


def first(scan):
    return next((k for k, x in enumerate(scan, 1) if fringe(x).resolved), None)
