"""Interrupt the release with only one L unresolved. Measure work, speed and spin."""

import argparse
import json
from math import atan2, cos, log, sin, sqrt

import numpy as np
from scipy.linalg import expm

from . import weak_midpoint as m

t, u = m.t, m.u
SEED = 79044661258117
STARTS = 2**62
KEY = (5, -1, 33, 34)
REFERENCE = ((3, -6, 4), (7, 3, -2))
TARGET = ((-6, 7, 2), (2, 2, 9))
CONTRAST = .18
KICK = .16
CHECK = .11


def select(b):
    keys, table = t.chart(b.words)
    index, = np.flatnonzero((keys == KEY).all(axis=1))
    return table[index, 6:9]


def release(priced=True):
    b = u.book()
    basis, spin = u.frame()
    tags = select(b)

    def half(side, wait):
        matrix, = t.r.propagate(b, basis, tags, priced, waits=[wait], side=side)
        return matrix

    return half(0, 19)@u.launch(spin), half(1, 38).T, spin


def meter(work, sign, contrast=CONTRAST):
    """Kraus matrices including the private random choice of contact."""
    if not work:
        return [np.diag(np.sqrt((1+sign*contrast*t.X)/2))]
    eye = np.eye(3)
    result = []
    for perm in ([1, 0, 2], [0, 2, 1]):
        even = (eye+eye[perm])/2
        result.append((sqrt(1-sign*contrast)*even+sqrt(1+sign*contrast)*(eye-even))/2)
    return result


def joint(x, b, spin, q, time, gain, work, marked=False):
    """Resolve the scale sign first. Include all spin failures on that branch."""
    z = expm(-1j*gain*time*t.H)@(np.exp(1j*q*t.X)[:, None]*x)
    paths = [np.diag(row)@z for row in np.eye(3)] if marked else [z]
    for sign in (-1, 1):
        arms = np.stack([a@v for a in meter(work, sign) for v in paths])
        norm = float(np.linalg.norm(arms)**2)
        y = (b@arms).reshape(-1, 8)
        chance = float(np.linalg.norm(y)**2)
        if chance:
            rho = y.T@y.conj()/chance
            distribution = m.distribution(rho, spin, REFERENCE, TARGET)
        else:
            distribution = np.full((4, 4), .25)
        yield norm, chance, distribution


def sample(rng, x, b, spin, q, time, gain, work, marked=False):
    negative, positive = table = list(joint(x, b, spin, q, time, gain, work, marked))
    mid = negative[0]+positive[0]
    n = int(rng.binomial(STARTS, mid))
    if n == 0:
        raise ArithmeticError("No relay flags")
    k = int(rng.binomial(n, positive[0]/mid))
    radius = (2*sqrt(log(8192/.01)/(2*n))+1e-10)/CONTRAST
    value = t.interval((2*k/n-1)/CONTRAST, radius)
    banks = []
    for trials, (p, arrival, distribution) in zip((n-k, k), table, strict=True):
        hits = int(rng.binomial(trials, arrival/p))
        banks.append(dict(failed=trials-hits, **m.bank(rng, hits, distribution)))
    return dict(missed=STARTS-n, signs=banks, reading=value)


def linear(*terms):
    bounds = [sorted(c*v for v in pair) for c, pair in terms]
    return np.sum(bounds, axis=0).tolist()


def speed(banks):
    weights = np.array([-11., 18., -9., 2.])/(6*t.STEP)
    remainder = t.STEP**3*1.5**4/4
    return linear(*[(w, bank["reading"]) for w, bank in zip(weights, banks, strict=True)],
                  (1, [-remainder, remainder]))


def estimate(ordinary, moving, gain):
    """Recover the work/speed scale without using the magnitude of the phase."""
    minus, plus = moving
    v = linear((.5, speed(plus["positions"])), (-.5, speed(minus["positions"])))
    price = linear((.5, plus["work"]["reading"]), (.5, minus["work"]["reading"]),
                   (-1., ordinary["reading"]))
    bill = sorted(a*b for a in price for b in gain)
    w = [bill[0], bill[-1]]
    mass = None
    if w[0] > 0 and v[0] > 0:
        mass = [2*w[0]/(v[1]**2+w[1]**2), 2*w[1]/(v[0]**2+w[0]**2)]
    return dict(speed=v, work=w, inertia=mass)


def steer(rng, x, zero):
    """Choose one reference axis on separate copies. Keep the common pilot phase."""
    axis, = m.axes(((7, 2, 3),), u.PAULI)
    answer = []
    for sign in (-1, 1):
        a = x@((np.eye(2)+sign*axis.T)/2)
        p = float(np.linalg.norm(a)**2)
        rho = t.tilt(a@a.conj().T/p, zero)
        speeds = [t.derivative(rng, p, t.tilt(rho, q), 1.) for q in (-np.pi/2, np.pi/2)]
        v = [t.interval(*row[1]) for row in speeds]
        bills = [t.draw(rng, p, np.vdot(t.H, t.tilt(rho, q)).real-1) for q in (0, np.pi)]
        w = [t.interval(*row[1]) for row in bills]
        answer.append(dict(sign=sign, chance=p, positions=[row[0] for row in speeds],
                           odd=[row[0] for row in bills],
                           speed=linear((.5, v[1]), (-.5, v[0])),
                           work=linear((.5, w[1]), (-.5, w[0]))))
    return answer


def report(x, b, spin, priced=True):
    seed = SEED+int(not priced)
    rng = np.random.default_rng(seed)
    mid = float(np.linalg.norm(x)**2)
    c = np.trace(x@x.conj().T, -1)/mid
    first = [t.draw(rng, mid, z) for z in (c.real, c.imag)]
    zero = -atan2(first[1][1][0], first[0][1][0])
    result = dict(seed=seed, starts=STARTS, priced=priced, mid=mid, pilot=first, zero=zero)
    result["marked"] = sample(rng, x, b, spin, zero, 0, 1., False, True)
    for name, gain in (("unit", 1.), ("half", .5)):
        def bank(q, step, work):
            return sample(rng, x, b, spin, zero+q, step*t.STEP, gain, work)

        clock, (z, dz) = t.draw(rng, 1., cos(gain))
        interval = np.arccos([z+dz, z-dz]).tolist()
        ordinary = bank(0., 0, True)
        idle = [bank(0., k, False) for k in range(4)]
        row = dict(clock=clock, gain=interval, ordinary=ordinary, idle=idle, rest=speed(idle))
        for label, angle in (("pilot", KICK), ("held", CHECK)):
            moving = [dict(work=bank(q, 0, True), positions=[bank(q, k, False) for k in range(4)])
                      for q in (-angle, angle)]
            row[label] = dict(records=moving, **estimate(ordinary, moving, interval))
        inertia = row["pilot"]["inertia"]
        if inertia is not None:
            row["forecast"] = {key: [factor/v for v in reversed(inertia)] for key, factor in
                               (("speed", sin(CHECK)), ("work", 1-cos(CHECK)))}
        result[name] = row
    result["reference"] = steer(rng, x, zero)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--park", action="store_true")
    active = not parser.parse_args().park
    print(json.dumps(report(*release(active), active), allow_nan=False, indent=2))
