"""One additional lower pays for a local transfer across the central cut."""

from operator import index

import numpy as np

from ...dynamics import PHASE_DENOMINATOR, RATE
from .arms import central, rotate
from .compare import filling_rotation, matched


def calibrate(field):
    """Turn a single store charge against the other end, wait and recombine."""
    f = index(field)
    phase = np.exp(-1j*np.array([f*f, (f+3)**2])/PHASE_DENOMINATOR)
    return [float(abs((phase[0] + r*phase[1])/2)**2) for r in (1, -1, 1j, -1j)]


def drop(rates):
    if not all(0 <= p <= 1 for p in rates):
        raise ValueError("Invalid store probabilities")
    a, b, c, d = rates
    if abs(np.hypot(a-b, d-c) - 1) > 1e-9:
        raise ValueError("Unresolved store phase")
    return float(np.arctan2(d-c, a-b))


def moves(s, fixed):
    """Return pairs of indices after and before a rightward store transfer."""
    n = s.n
    if not fixed:
        left, right, _ = s.pairs[n-1]
        return left, right
    left, right, _ = s.pairs[n-2]
    other, _, _ = s.pairs[n]
    before, common, _ = np.intersect1d(left, other, return_indices=True)
    after = [s.lookup[tuple(np.where(s.words[k] == n, n+1, s.words[k]))]
             for k in right[common]]
    return np.array(after), before


def comparison(s, field, divisor, fixed=False):
    """Order the store ports right, left. The instrument is active for one exposure."""
    f = index(field)
    div = index(divisor)
    if div <= 0:
        raise ValueError("Use a positive attenuation divisor")
    coupling = RATE/div
    size = len(s.words)
    prices = np.array([(f+3)**2, f*f])/PHASE_DENOMINATOR
    h = np.kron(np.eye(2), s.h) + np.kron(np.diag(prices), np.eye(size))
    out, start = moves(s, fixed)
    h[out, start+size] = h[start+size, out] = coupling
    return h


def pulse(s, angles, field, divisor, *, reverse=False):
    """Read the store and undo the target preparation on the complete guides."""
    reference = filling_rotation(s.n, angles)
    shifted = rotate(*central(s.n), np.pi/2) @ reference
    incoming, target = (shifted, reference) if reverse else (reference, shifted)
    v, w = [s.prepare(s.launch(), u) for u in (incoming, target)]
    # Edge weights of the central ports have product 2/(n+1).
    return expose(s, field, divisor, (s.n+1)*divisor, v, w, False, reverse)


def channels(s, angles, line):
    """Two orthogonal promoted inputs and one common target at fixed arm loads."""
    if s.n != 5 or line not in (1, 2):
        raise ValueError("Select one of the two calibrated mobile lines")
    ref = filling_rotation(s.n, angles)
    a, b = central(s.n)
    (x, y), (u, v) = matched(s.n, line)
    xa, xb, ua, ub = [ref @ port for port in (x, y, u, v)]
    left = rotate(xa, ua, np.pi/2) @ ref
    right = rotate(xb, ub, np.pi/2) @ ref
    target = rotate(xb, b, np.pi/2) @ rotate(a, xa, np.pi/2) @ left
    return tuple(s.prepare(s.launch(), z) for z in (left, right, target))


def balanced(s, angles, field, divisor, line, *, sign=1, reverse=False):
    """Two local rightward moves. The centre cursor is conserved on every word."""
    if sign not in (1, -1):
        raise ValueError("The launch sign must be plus or minus")
    left, right, target = channels(s, angles, line)
    v = (left + sign*right)/np.sqrt(2)
    t = round(12*np.sqrt(2)*divisor)
    if reverse:
        v, target = target, v
    return expose(s, field, divisor, t, v, target, True, reverse)


def expose(s, field, divisor, t, v, target, fixed, reverse):
    before = np.zeros((2, len(v)), complex)
    before[int(not reverse)] = v
    energies, columns = np.linalg.eigh(comparison(s, field, divisor, fixed))
    u = columns @ (np.exp(-1j*t*energies)*(columns.T @ before.ravel()))
    success, missed = u.reshape(2, -1)[::(-1 if reverse else 1)]
    moved = float(np.vdot(success, success).real)
    joint = float(abs(np.vdot(target, success))**2)

    def cost(state):
        fields, pairs, ends = s.work(state)
        return float(sum(fields) + sum(pairs) + ends)

    gained = cost(success) + cost(missed) - cost(v)
    paid = drop(calibrate(field))*moved*(-1 if reverse else 1)
    left, right = moves(s, fixed)
    # The switch setting reads the joint odd and even projections on each pair.
    x, y = u.reshape(2, -1)
    even = np.linalg.norm(x[left]+y[right])**2 / 2
    odd = np.linalg.norm(x[left]-y[right])**2 / 2
    switch = float((odd-even)*RATE/divisor)
    return dict(count=t, store_change=moved, joint=joint,
                guide_gain=gained, store_paid=paid, switch=switch)
