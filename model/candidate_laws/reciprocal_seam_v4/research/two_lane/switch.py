"""Check the work of every switch for a single release, including the two trees."""

from math import pi

import numpy as np
from scipy.linalg import block_diag, expm

from . import apparatus, guide

N = guide.SIZE


def parallel(pairs):
    """Three exposures give each balanced comparison up to one common phase."""
    a = np.zeros((N, N))
    b = np.zeros_like(a)
    for i, j in pairs:
        a[j, j] = pi/2
        b[np.ix_([i, j], [i, j])] = guide.RATE*(np.eye(2)-guide.X)
    idle = set(range(N))-{i for pair in pairs for i in pair}
    for k in idle:
        b[k, k] = guide.RATE
    return (a, b, a)


def layers():
    for step in (1, 2, 4, 8, 16):
        pairs = [(i, i+step) for i in range(guide.WIDTH) if not i & step]
        if step == 1:
            pairs.append((guide.WIDTH, guide.WIDTH+1))
        yield from parallel(pairs)


def audit(filled, case, *, depth=0):
    """Each step changes the generator before exposing the occupied inputs."""
    active = block_diag(guide.graph(depth=depth), guide.STORE)
    rho = apparatus.start(filled, case)
    coupling = np.zeros_like(active)
    i, j = apparatus.indices(case)
    coupling[np.ix_([i, j], [i, j])] = guide.RATE*(np.eye(2)-guide.X)
    tree = list(layers())
    schedule = tree+[coupling, coupling]+tree[::-1]
    reference = 3*guide.RATE*np.eye(N)
    previous = active
    bills = []
    for h in schedule:
        bills.append(float(np.trace((h+reference-previous) @ rho).real))
        previous = h+reference
        rho = guide.apply(rho, expm(-1j*h))
    bills.append(float(np.trace((active-previous) @ rho).real))
    diff = np.linalg.norm(rho-apparatus.launch(filled, case, 2))
    if diff > 1e-10:
        raise ValueError("The scheduled pulses changed the delivery")
    return bills
