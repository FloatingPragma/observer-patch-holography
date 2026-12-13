"""Weigh a sharp relay charge and test spin delivery on the same releases."""

import argparse
import json
from math import factorial, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from . import weak_relay as t

u = t.u
SEED = 79044661258115
STARTS = 2**59
WAIT = 24
SLOT = 2
RETURN = 3/8
REFERENCE = ((4, 7, 6), (9, -2, -3))
TARGET = ((-5, -11, -1), (-8, 2, -9))


def flag_bound(time, windows):
    """Upper bound on a successful reversal while all load and charge flags pass."""
    return min(1., (windows*(15*time/windows)**19/factorial(19))**2)


def resolve(left, right, spin, *, copy_ends=False, copy_reference=False):
    """Fix the L at Z port 1. Keep or mark the endpoint configurations."""
    x = left@u.launch(spin)
    mid = float(np.linalg.norm(x)**2)
    if copy_ends:
        # Keep a distinct environment for every endpoint word.
        y = (right[:, :, None]*x[:, None, :]).reshape(-1, 8)
    else:
        # The second leg is a transpose by real symmetric evolution.
        y = (right.T@x).reshape(1, 8)
    arrival = float(np.linalg.norm(y)**2)
    rho = y.T@y.conj()/arrival
    if copy_reference:
        rho *= np.kron(np.ones((4, 4)), np.eye(2))
    return mid, arrival, rho


def axes(directions, basis):
    return [np.tensordot(v/np.linalg.norm(v), basis, axes=1) for v in directions]


def distribution(rho, spin, reference=REFERENCE, target=TARGET):
    """Joint sign probabilities. Random settings follow both heralds."""
    probs = []
    for a in axes(reference, u.PAULI):
        for b in axes(target, spin):
            row = []
            for s in (1, -1):
                for v in (1, -1):
                    op = np.kron(np.eye(4)+v*b, np.eye(2)+s*a)/4
                    row.append(np.vdot(op, rho).real)
            probs.append(row)
    p = np.array(probs)
    if p.min() < -1e-13 or abs(p.sum(axis=1)-1).max() > 1e-12:
        raise ArithmeticError("Incomplete spin instrument")
    return np.maximum(p, 0.)


def bank(rng, n, prob):
    counts = rng.multinomial(n, prob.ravel()/4).reshape(4, 4)
    if n == 0:
        return dict(arrivals=0, counts=counts.tolist(), chsh=None)
    score = 4*np.array([1, 1, 1, -1])@counts@[1, -1, -1, 1]/n
    radius = 8*sqrt(log(8192/.01)/(2*n))
    return dict(arrivals=int(n), counts=counts.tolist(), chsh=t.interval(score, radius))


def packet():
    # Four coherent routes from the known port, followed by uniform return.
    return np.array([1., 2., 1.])/sqrt(6)


def measure(rng, mid, arrival, rho, spin, gain=None):
    """The charge slot is restored before the second release on every scale sign."""
    selected = int(rng.binomial(STARTS, mid))
    entered = selected
    position = [1.]
    if gain is not None:
        entered = int(rng.binomial(selected, RETURN))
        a = expm(-1j*gain*t.H)@(np.exp(1j*pi*t.X/2)*packet())
        position = abs(a)**2
    probes = rng.multinomial(entered, position)
    arrivals = rng.binomial(probes, arrival/mid)
    p = distribution(rho, spin)
    return dict(missed=STARTS-selected, refused=selected-entered, entered=probes.tolist(),
                failed=(probes-arrivals).tolist(),
                spins=[bank(rng, k, p) for k in arrivals])


def report(left, right, spin, priced=True):
    rng = np.random.default_rng(SEED+int(not priced))
    mid, arrival, rho = resolve(left, right, spin)
    result = dict(priced=priced, starts=STARTS, seed=SEED+int(not priced), wait=WAIT,
                  mid=mid, arrival=arrival, plain=measure(rng, mid, arrival, rho, spin),
                  repeated={n: flag_bound(2*WAIT, n) for n in (256, 512)})
    for name in ("copy_ends", "copy_reference"):
        control = resolve(left, right, spin, **{name: True})
        result[name] = measure(rng, *control, spin)
    local = np.outer(packet(), packet())
    for name, gain in (("unit", 1.), ("half", .5)):
        # Trace over the endpoints and reference. No operation uses their records.
        response = t.read(rng, mid*RETURN, np.kron(local, np.eye(2)/2), gain)
        result[name] = dict(motion=response, joint=measure(rng, mid, arrival, rho, spin, gain))
    return result


def run(priced=True):
    spin, _, left, right = t.legs([WAIT], priced, both=True)
    return report(left[0, :, SLOT], right[0, :, SLOT], spin, priced)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--park", action="store_true")
    print(json.dumps(run(not parser.parse_args().park), allow_nan=False, indent=2))
