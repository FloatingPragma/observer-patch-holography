"""Prepare the exchange sector by asking only whether two holders separate."""

from fractions import Fraction
from itertools import permutations
from math import factorial
from operator import index

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE, Sector
from .source import choose


def contact(field, gain=RATE):
    """Expose one ordinary v4 edge for one count, independently on each track."""
    s = Sector([(0, 1)], {0: 5, 1: 0}, [field])
    h = s.hamiltonian.copy()
    h += (gain - RATE)*np.array([[1., -1.], [-1., 1.]])
    return expm(-1j*h)


def cycle(size):
    return tuple(range(0, size-1, 2)) + tuple(range(1, size-1, 2))


def exchanges(size):
    orders = list(permutations(range(size)))
    ids = {w: i for i, w in enumerate(orders)}
    return np.array([[ids[w[:j]+(w[j+1], w[j])+w[j+2:]] for w in orders]
                     for j in range(size-1)])


def attempt(first, passes=96, gain=RATE):
    """All attempts start sharp. The first joint arrival ends the attempt."""
    if index(passes) <= 0:
        raise ValueError("Expose at least one pass")
    bias = choose(10, first)
    moves = exchanges(5)
    # On a split, both stays and both transfers give the same common
    # determinant phase, with opposite signs. Strip only that phase.
    prob = [abs(contact(f, gain)[1, 0])**2 for f in bias[:4]]
    v = np.zeros(factorial(5))
    v[0] = 1.
    failures = []
    paid = 0.
    for _ in range(passes):
        for j in cycle(5):
            p = prob[j]
            other = v[moves[j]]
            paid += v @ v
            # One entry per stop and collision side, before conditioning.
            bunch = p*(1-p)*np.sum((v+other)**2)/2
            failures.append((bunch, bunch))
            v = (1-p)*v - p*other
    return v, np.array(failures), paid


def certificate():
    """Exact row bound for eight passes, plus a perturbation for all 32 contacts."""
    n = factorial(5)
    moves = exchanges(5)
    counts = np.zeros(n, dtype=np.int64)
    counts[0] = 1
    for _ in range(8):
        for j in cycle(5):
            counts += counts[moves[j]]
    total = 2**32
    if sum(counts) != total:
        raise ValueError("Incomplete swap enumeration")
    balanced = Fraction(int(sum(abs(n*counts-total))), n*total)
    return balanced + 32*Fraction(68, 10**6)


def receipt(first, gain=RATE):
    v, failures, paid = attempt(first, gain=gain)
    success = float(v @ v)
    return dict(success=success, joint_left=float(failures[:, 0].sum()),
                joint_right=float(failures[:, 1].sum()),
                mean_tests=float(paid/success), mean_restarts=1/success-1,
                failure_after_551=(1-success)**551)
