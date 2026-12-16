"""Propagate a delivered orbital on coherent copies of the filled array."""

from itertools import product

import numpy as np

from .... import guide
from ... import spatial
from ...packet.bank import profile
from .. import Q, T, bench, ORIGIN, store
from . import ATTEMPTS, SCHEDULE


def applied(axis, sign, change):
    """Charge link phase along one axis. Controls preserve the rest matrix."""
    if change not in ("common", "slow", "scalar", "flip"):
        raise ValueError("Unknown motion")
    direction = np.eye(3)[axis]
    k = Q*sign*direction
    speed = spatial.SLOPE
    if axis == 2:
        speed *= {"slow": .9, "flip": -1.}.get(change, 1.)
    h = spatial.spatial(bench.DEPTH, k, speed)
    if change == "scalar":
        # A separate, nonlocal law replaces sigma dot sin(k) by |sin(k)| I.
        size = h.shape[0]//2
        h[:size, :size] = speed*np.sin(Q)*np.eye(size)
        h[size:, size:] = -h[:size, :size]
    return T*h


def turns(hold, change):
    result = []
    for axis in range(3):
        motions = []
        for sign in (-1, 1):
            values, vectors = np.linalg.eigh(applied(axis, sign, change))
            motions.append((vectors*np.exp(-1j*hold*values)) @ vectors.conj().T)
        result.append(motions)
    return np.array(result)


def circuit(motions, path, initial):
    """Coherent output and the unselected path average for the work balance."""
    amplitude = initial
    density = initial @ initial.conj().T/2
    for i, j in path:
        after = np.zeros_like(amplitude)
        total = np.zeros_like(density)
        for a, b, order in product((0, 1), repeat=3):
            x, y = motions[i, a], motions[j, b]
            op = x @ y if order else y @ x
            after += (-1)**(a+b+order)*(op @ amplitude)/8
            total += op @ density @ op.conj().T/8
        amplitude, density = after, total
    return amplitude, density


def compare(array, side, change="common"):
    """Use the accepted stationary doublet and the complete 32-seat drive."""
    if side not in (1, -1) or array.coupling != 1.:
        raise ValueError("Use the registered comparison coupling and a signed bank")
    rest = T*guide.matrix(bench.DEPTH)
    values, states = np.linalg.eigh(rest)
    work = side*(values+array.fee)
    block = states[:, (side*values > 0) & (work > 0) & (work < 1)]
    if block.shape[1] != 2:
        raise ValueError("Require one admitted doublet")
    w = profile(bench.DEPTH)
    seat = np.kron((np.r_[w, side*w[::-1]]/np.sqrt(2))[:, None], np.eye(2))
    projected = block @ (block.conj().T @ seat)
    norm = np.sum(abs(projected)**2, axis=0)
    admitted = np.mean(norm)/array.period
    if not np.allclose(norm/array.period, store.measures(array, side, ORIGIN, False)[0],
                       atol=1e-14, rtol=0):
        raise ValueError("Additional winding passes the work gate")
    initial = projected/np.sqrt(norm)
    blank = initial @ initial.conj().T/2
    contrasts, excess = [], []
    for hold, first, second in SCHEDULE:
        pulses = turns(hold, change)
        a, pa = circuit(pulses, first, initial)
        b, pb = circuit(pulses, second, initial)
        # Randomize input and output spins independently. The launch sign
        # cancels every diagonal block of the filled background.
        cross = np.vdot(seat.conj().T @ a, seat.conj().T @ b).real
        contrasts.append(cross/(4*array.period))
        excess.append(side*np.trace(rest @ ((pa+pb)/2-blank)).real)
    return admitted, np.array(contrasts), np.array(excess)


def expose(array, rng, side, change):
    admission, scores, work = compare(array, side, change)
    total = rng.binomial(ATTEMPTS, admission, size=len(scores))
    hits = rng.binomial(total, (1+scores)/2)
    return dict(counts=np.column_stack((ATTEMPTS-total, total-hits, hits)).tolist(),
                excess=work.tolist())
