"""Interrogate the single negative left in a relay while retaining R's reference."""

import argparse
import json
from math import atan2, cos, log, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm

from . import weak_response as r

u, c = r.u, r.c
SEED = 79044661258113
TRIALS = 2**51
# Exploration fixed the relay, time and witness vector before sampling.
PROBES = ((19, 2, (1, 3j, -4j, 1-2j, 3+2j, -2j)),
          (28, 0, (3, -2, -3-2j, -3-1j, -1+1j, 2+2j)),
          (30, 0, (4, -1j, -1-2j, -3-3j, -1-1j, 2+2j)))
X = np.arange(-1., 2.)
H = np.array([[1., -1., 0.], [-1., 2., -1.], [0., -1., 1.]])/2
STEP = .025


def chart(words):
    """Split off one definite relay L without reading either endpoint."""
    levels = np.array([0]*12+[4]*12+[1]*3+[2]*3+[3]*3+[0, 4, 0, 4])
    v = levels[words]
    q = c.shift(words, third=True)[:, :4]//3
    n = np.array([(v > i).sum(axis=1)+(v[:, 3] > i)-2 for i in range(4)]).T
    # Retain exactly one descending step, at an interior relay.
    keep = (q == n).all(axis=1) & (q[:, 0] == 1) & (q[:, -1] == 0)
    keep &= (q[:, :-1] >= q[:, 1:]).all(axis=1)
    ids = np.flatnonzero(keep)
    legs = words[ids].copy()
    moving = (legs >= 24) & (legs < 33)
    if not (moving.sum(axis=1) == 1).all() or moving[:, [0, 3]].any():
        raise ArithmeticError("The accepted relay must hold exactly one L")
    slots = legs[moving]-24
    legs[moving] = -1
    keys, inverse = np.unique(legs, axis=0, return_inverse=True)
    table = np.full((len(keys), 9), -1)
    table[inverse, slots] = ids
    if (table < 0).any() or table.size != len(ids):
        raise ArithmeticError("Incomplete cut chart")
    return keys, table


def legs(waits, priced=True, both=False):
    """Evolve independently from both endpoints when a final flag is requested."""
    b = u.book()
    basis, spin = u.frame()
    keys, table = chart(b.words)

    def half(side):
        data = r.propagate(b, basis, table.ravel(), priced, waits=waits, side=side)
        return data.reshape(len(waits), len(keys), 9, 4)

    return spin, keys, half(0), half(1) if both else None


def state(v, spin):
    """Trace both ends. Order is three signed slots times two reference signs."""
    a = (v@u.launch(spin)).reshape(len(v), 6)
    rho = a.T@a.conj()
    prob = float(np.trace(rho).real)
    return prob, rho/prob


def partial(x):
    return x.reshape(3, 2, 3, 2).transpose(0, 3, 2, 1).reshape(6, 6)


def local_basis():
    for i, x in enumerate(np.eye(3)):
        yield np.outer(x, x)
        for y in np.eye(3)[:i]:
            e = np.outer(y, x)
            yield e+e.T
            yield 1j*(e.T-e)


def draw(rng, chance, expected):
    """Binary score with randomized ties. All preparation failures retained."""
    n = int(rng.binomial(TRIALS, chance))
    if n <= 0 or abs(expected) > 1+1e-12:
        raise ArithmeticError("Check accepted bank")
    k = int(rng.binomial(n, np.clip((1+expected)/2, 0, 1)))
    radius = 2*sqrt(log(8192/.01)/(2*n))+1e-10
    return [TRIALS-n, n-k, k], (2*k/n-1, radius)


def interval(mean, rad):
    return [float(mean-rad), float(mean+rad)]


def witness(rng, prob, rho, vector):
    """Reconstruct the signed witness from local products only."""
    a = np.array(vector)/np.linalg.norm(vector)
    op = partial(np.outer(a, a.conj()))
    counts, estimates, weights = [], [], []
    for left in local_basis():
        for right in (np.eye(2), *u.PAULI):
            x = np.kron(left, right)
            weight = np.vdot(x, op).real/np.vdot(x, x).real
            hits, estimate = draw(rng, prob, np.vdot(x, rho).real)
            counts.append(hits)
            weights.append(weight)
            estimates.append(estimate)
    y, dy = np.array(estimates).T
    return dict(counts=counts, reading=interval(weights@y, np.abs(weights)@dy))


def tilt(m, q):
    e = np.exp(1j*q*X)
    return m*e[:, None]*e.conj()


def motion(m, time, gain):
    step = expm(-1j*gain*time*H)
    return float((X@np.diag(step@m@step.conj().T)).real)


def derivative(rng, prob, m, gain):
    """Estimate speed from four separate position readings and a certified remainder."""
    data = [draw(rng, prob, motion(m, STEP*k, gain)) for k in range(4)]
    v, dv = np.array([a for _, a in data]).T
    w = np.array([-11., 18., -9., 2.])/(6*STEP)
    return [x for x, _ in data], (w@v, np.abs(w)@dv+STEP**3*1.5**4/4)


def read(rng, prob, rho, gain):
    m = rho.reshape(3, 2, 3, 2).trace(axis1=1, axis2=3)
    counts = {}

    def channel(name, value):
        counts[name], result = draw(rng, prob, value)
        return result

    # Null the current on a pilot. Keep this setting on independent copies.
    first = np.trace(m, -1)
    x, _ = channel("cos", first.real)
    y, _ = channel("sin", first.imag)
    zero = -atan2(y, x)
    a = tilt(m, zero)
    c1, d1 = channel("nearest", np.trace(a, -1).real)
    c2, d2 = channel("outer", np.trace(a, -2).real)
    impulse = interval(2*(c1-c2), 2*(d1+d2))
    velocity = []
    for label, q in (("plus", pi/2), ("minus", -pi/2), ("zero", 0), ("hold", .4)):
        counts[label], pair = derivative(rng, prob, tilt(a, q), gain)
        velocity.append(pair)
    (vp, dp), (vn, dn), (v, dv), (held, err) = velocity
    slope, ds = (vp-vn)/2, (dp+dn)/2
    prediction = interval(v*cos(.4)+slope*sin(.4), dv*cos(.4)+ds*sin(.4))
    if not 0 < slope-ds or impulse[0] <= 0:
        inertia = None
    else:
        inertia = [float(impulse[0]/(slope+ds)), float(impulse[1]/(slope-ds))]
    # A neutral dimer measures the gain in an independent bank.
    z, dz = channel("clock", cos(gain))
    lo, hi = np.arccos([z+dz, z-dz])
    work = []
    for label, q in (("ordinary", 0), ("opposite", pi)):
        # Score one on odd for a random edge, minus one on even.
        work.append(channel(label, np.vdot(H, tilt(a, q)).real-1))
    (p, ep), (s, es) = work
    curvature = [lo*(s-p-ep-es)/2, hi*(s-p+ep+es)/2]
    sine = None
    if slope > ds and c1 > d1:
        sine = [float((c1-d1)/(slope+ds)), float((c1+d1)/(slope-ds))]
    return dict(zero=zero, impulse=impulse, speed=interval(slope, ds), mass=inertia,
                sine_moment=interval(c1, d1), sine_ratio=sine,
                initial=interval(v, dv), forecast=prediction, held=interval(held, err),
                work=curvature, counts=counts)


def report(data, spin):
    rng = np.random.default_rng(SEED)
    result = []
    for v, (wait, offset, vector) in zip(data, PROBES, strict=True):
        prob, rho = state(v[:, 3*offset:3*offset+3], spin)
        marked = rho*np.kron(np.eye(3), np.ones((2, 2)))
        result.append(dict(wait=wait, relay=c.BEARINGS[offset], chance=prob,
                           joint=witness(rng, prob, rho, vector),
                           marked=witness(rng, prob, marked, vector),
                           standard=read(rng, prob, rho, 1.),
                           half=read(rng, prob, rho, .5)))
    return dict(seed=SEED, trials=TRIALS, readings=result)


def run(priced=True):
    spin, _, data, _ = legs([row[0] for row in PROBES], priced)
    return report(data, spin)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--park", action="store_true")
    print(json.dumps(run(not parser.parse_args().park), allow_nan=False, indent=2))
