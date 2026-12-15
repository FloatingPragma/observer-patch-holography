"""A signed local exchange distinguishes the two spectra after a common phase step."""

from math import cos, hypot, log, pi, sin, sqrt

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ..internal_charge.contacts import REST, SITES, axes
from . import fringes
from .bank import settings
from .release import Release, detector

STOPS = (1, 2, 4)
ANGLE = pi/4


def predict(d, gain, heavy, theta):
    """Only unexposed readings and the applied phase enter these six rates."""
    u = 1-cos(theta)
    freq = hypot(d, 2*gain*sin(theta/2))
    eta = -1 if heavy else 1
    result = []
    for t in STOPS:
        r = sin(t*freq)/freq
        result.append([.5-gain*r*(d*u*r+eta*sign*sin(theta)*cos(t*freq))
                       for sign in (-1, 1)])
    return np.array(result)


def probe(axis, *, fork=True, full=False, polar=True, theta=ANGLE):
    base = Release(fork=fork, full=full)
    calibrate = fringes.fringe(base, REST)[0]
    a = fringes.angle(calibrate)
    _, masses, g = settings(base)
    phase = np.zeros((3, SITES))
    phase[axis] = theta
    s = Release(fork=fork, full=full, phase=phase, polar=polar)
    prepared = []
    expected = []
    for heavy, d in enumerate(masses):
        frame = detector(s, REST, a, heavy)
        prepared.append(frame[:, :2] @ np.linalg.eigh(axes()[axis])[1])
        expected.append(predict(d, g, heavy, theta))
    inputs = np.column_stack(prepared)
    out = expm_multiply(-1j*s.h, inputs, start=0, stop=max(STOPS), num=max(STOPS)+1)
    rates = []
    for t in STOPS:
        # Read the local Y times Z comparison. No spin or pair fit in the detector.
        probabilities = np.linalg.norm(out[t]+s.paths[0] @ out[t], axis=0)**2/4
        rates.append(probabilities.reshape(2, 2))
    return np.array(expected), np.array(rates).transpose(1, 0, 2)


def sample(axis=0, trials=100_000, seed=311, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    expected, rates = probe(axis)
    hits = np.random.default_rng(seed).binomial(trials, rates)
    error = sqrt(log(2*rates.size/risk)/(2*trials))+1e-10
    sign = (hits[:, 1, 0]-hits[:, 1, 1])/trials
    return dict(seed=seed, trials=trials, risk=risk, predicted=expected.tolist(),
                observed=rates.tolist(), hits=hits.tolist(), error=error,
                contrast=np.column_stack([sign-2*error, sign+2*error]).tolist())
