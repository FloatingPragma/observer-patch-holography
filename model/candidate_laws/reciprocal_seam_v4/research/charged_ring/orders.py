"""Filter the seven-track order. Compare translation of one and two packets."""

from fractions import Fraction
from functools import lru_cache
from math import factorial, sqrt

import numpy as np
from scipy.linalg import expm

from ..filled_arms.separation import cycle, exchanges
from .release import EYE, wave

N = factorial(7)


@lru_cache(maxsize=1)
def moves():
    return exchanges(7)


def certificate():
    """Total-variation row sum without the factor one half, plus splitter error."""
    count = np.zeros(N, dtype=object)
    count[0] = 1
    for _ in range(16):
        for j in cycle(7):
            count += count[moves()[j]]
    if sum(count) != 2**96:
        raise ValueError("Incomplete enumeration")
    return Fraction(sum(abs(N*count-2**96)), N*2**96) + 96*Fraction(15, 10**6)


def prepare(s, passes=224):
    """Apply the unnormalized split rule. Keep both rejected branches at every count."""
    if not isinstance(passes, int) or passes < 1:
        raise ValueError("Use a positive number of passes")
    transfers = []
    for j in range(6):
        h = s.idle[j:j+2, j:j+2] + s.gain*np.array([[1., -1.], [-1., 1.]])
        transfers.append(abs(expm(-1j*h)[0, 1])**2)
    v = np.zeros(N)
    v[0] = 1.
    losses = []
    tests = 0.
    for _ in range(passes):
        for j in cycle(7):
            p = transfers[j]
            tests += v @ v
            other = v[moves()[j]]
            joint = p*(1-p)*np.sum((v+other)**2)/2
            losses.append((joint, joint))
            v = (1-p)*v - p*other
    return v, np.asarray(losses), tests


def swap_overlap(v):
    """Exchange slots 5 and 6 after the common preparation, without a parity formula."""
    return float((v @ v[moves()[5]])/(v @ v))


def report(s):
    v, loss, tests = prepare(s)
    success = float(v @ v)
    return dict(success=success, joint=loss.sum(axis=0).tolist(),
                mean_tests=float(tests/success), swap=swap_overlap(v),
                block_bound=float(certificate()))


def packets(s, upper):
    """Two orthogonal upper-band inputs related by a booked half turn."""
    d, g = s.controls()
    if upper == 1:
        d = -d
    terms = []
    for k in range(6):
        if k == 3:
            terms.append(wave(upper))
            continue
        z = -g*(1+np.exp(-2j*np.pi*k/6))
        _, modes = np.linalg.eigh([[d, z], [z.conjugate(), -d]])
        v = modes[:, 1].astype(complex)
        v *= np.exp(-1j*np.angle(v[upper]))
        terms.append(np.column_stack([wave(i, k) for i in (0, 1)]) @ v)
    a = sum(terms)/sqrt(6)
    b = a.copy()
    b[:12] = np.roll(a[:12], 6)
    return a, b


def translate(steps):
    u = EYE.copy()
    u[:12] = np.roll(u[:12], steps, axis=0)
    return u


def visibility(columns, steps):
    """Sum and difference of a controlled translation and an idle comparison."""
    v = np.column_stack(columns)
    return np.linalg.det(v.conj().T @ translate(steps) @ v)


def turns(s, upper):
    common = s.spectators(upper)
    a, b = packets(s, upper)
    inputs = dict(empty=[EYE[12], EYE[13]], one=[a, EYE[12]],
                  pair=[a, b], stationary=[wave(upper), EYE[12]])
    return {name: [float(visibility(common+columns, j).real) for j in (6, 12)]
            for name, columns in inputs.items()}
