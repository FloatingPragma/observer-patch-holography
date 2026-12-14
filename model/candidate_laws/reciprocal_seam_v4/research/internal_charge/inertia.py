"""Infer a current response from two weak phase steps and a neutral pulse."""

from math import asin, cos, log, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from .contacts import REST, SIDE, SITES, Release, axes, port, shift

STEPS = (pi/64, pi/32)
STOPS = (16, 32)


def impulse(tree, axis, theta, *, full=True, hole=False):
    """Return one path calibration and the signed-port counts before subtraction."""
    phase = np.zeros((3, SITES))
    phase[axis] = theta
    s = Release(tree, phase=phase, full=full)
    base = port(REST, full)
    readings = []
    for sign, chi in zip((-1, 1), np.linalg.eigh(axes()[axis])[1].T, strict=True):
        pair = base @ np.kron(np.eye(2), chi[:, None])
        h = pair.conj().T @ (s.h @ pair)
        if np.linalg.norm(s.h @ pair-pair @ h) > 1e-10:
            raise ValueError("Current ports leak to other addresses")
        # dH/dtheta divided by the contact gain, in the two occupied directions.
        y = 1j*sign*np.exp(1j*sign*theta)
        analyser = np.linalg.eigh([[0, y], [y.conjugate(), 0]])[1]
        rows = []
        for t in STOPS:
            p = abs(analyser.conj().T @ expm(-1j*t*h))**2
            # The reference occupies the inlet. Addition fills both slots,
            # removal empties both. Other momenta do not reach either detector.
            rows.append([p[:, 1], np.zeros(2) if hole else p.sum(axis=1)])
        readings.append(rows)
    walk = np.exp(1j*theta)*shift(axis)
    loop = (walk**SIDE)[0, 0]
    return float(abs(1-1j*loop)**2/4), np.array(readings)


def measure(tree, axis=0, **options):
    neutral = Sector([(0, 1)], {0: 4, 1: 0}, [0]).distribution(1)[(0, 4)]
    path, currents = zip(*(impulse(tree, axis, a, **options) for a in STEPS), strict=True)
    return float(neutral), np.asarray(path), np.array(currents)


def ratio(num, den):
    if min(*num, *den) <= 0:
        raise ValueError("No resolved positive ratio")
    return num[0]/den[1], num[1]/den[0]


def read(neutral, path, currents, error):
    """A signed current intercept. No spectral, price, or store inputs."""
    if (np.shape(path) != (2,) or np.shape(currents) != (2, 2, 2, 2, 2)
            or not 0 < error < .1):
        raise ValueError("Supply both spin signs, impulses, stops and preparations")
    data = np.r_[neutral, path, np.ravel(currents)]
    if not np.all((-error <= data) & (data <= 1+error)):
        raise ValueError("Invalid port probabilities")
    if not error < neutral < 1-error:
        raise ValueError("Unresolved neutral rate")
    speed = tuple(asin(sqrt(neutral+i)) for i in (-error, error))
    # Difference of the two flags, then charged minus reference, averaged over spin.
    traces = np.diff(np.asarray(currents), axis=-1)[..., 0]
    values = (traces[..., 1]-traces[..., 0]).mean(axis=1)
    pairs = []
    for p, (a, b) in zip(path, values, strict=True):
        if not .5+error < p < 1-error or min(a, b) <= 4*error:
            raise ValueError("Unresolved phase or current")
        angles = [asin(2*(p+i)-1)/SIDE for i in (-error, error)]
        x = tuple(2*(1-cos(t)) for t in angles)
        e = 4*error
        drift = ratio((2*(a-e)**2, 2*(a+e)**2), (4*a-b-5*e, 4*a-b+5*e))
        y = ratio(tuple(sin(t) for t in angles), drift)
        pairs.append((x, y))
    (x, y), (u, v) = pairs
    slope = ratio((v[0]-y[1], v[1]-y[0]), (u[0]-x[1], u[1]-x[0]))
    intercept = y[0]-slope[1]*x[1], y[1]-slope[0]*x[0]
    if not intercept[0]*slope[0] <= 1 <= intercept[1]*slope[1]:
        raise ValueError("The intercept and slope cannot be reciprocal")
    return dict(speed=speed, slope=slope, intercept=intercept,
                inertia=ratio(intercept, speed),
                energy=(intercept[0]*speed[0], intercept[1]*speed[1]))


def sample(tree, trials=2_000_000, seed=311, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    neutral, path, ports = measure(tree)
    guard = 1e-10
    probabilities = np.r_[neutral, path, ports.ravel()]
    if np.min(probabilities) < -guard or np.max(probabilities) > 1+guard:
        raise ValueError("Invalid computed rates")
    hits = np.random.default_rng(seed).binomial(trials, np.clip(probabilities, 0, 1))
    error = sqrt(log(2*len(hits)/risk)/(2*trials)) + guard
    observed = hits/trials
    return dict(seed=seed, trials=trials, risk=risk, hits=hits.tolist(),
                ideal=read(neutral, path, ports, guard),
                sampled=read(observed[0], observed[1:3], observed[3:].reshape(ports.shape), error))
