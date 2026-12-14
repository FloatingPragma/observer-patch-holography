"""Resolve two frequencies without entering a line energy or choosing its orbit."""

from math import atan2, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from ..charged_ring import frames, spin
from ..contact_order.speed import STOPS, line
from ..internal_charge.balance import supply
from ..internal_charge.contacts import SITES, port
from .release import EVEN, I, ODD

PITCHES = (0., pi/2, pi)
INPUTS = np.array([np.kron(e, EVEN) for e in (EVEN, ODD, *I)]).T


def reference(s):
    """Match both store orientations and four odd neutral exchange signs."""
    common = 0.
    if s.full:
        code = frames.code()[0][:, 0]
        common = np.vdot(code, spin.energy() @ code).real
    if abs(np.mean(s.stores)-np.mean(s.fields)) > 1e-12:
        raise ValueError("The parked pair does not match the guide's electric mean")
    return np.mean(s.stores)+4*supply(0)[0]/3+common


def fringe(s, q):
    """Interfere the selected pitch with idle on replicas, counting every output."""
    w = port(q, s.full)[:s.dim*SITES, :2]
    all_modes = np.kron(np.eye(4), w)
    h = all_modes.conj().T @ (s.h @ all_modes)
    if np.linalg.norm(s.h @ all_modes-all_modes @ h) > 1e-10:
        raise ValueError("The selected pitch leaks")
    step = expm(-1j*(h-reference(s)*np.eye(8)))
    v = np.kron(INPUTS, np.eye(2)[:, :1])
    return np.array([np.linalg.norm(v+np.linalg.matrix_power(step, n) @ v, axis=0)**2/4
                     for n in STOPS])


def rates(s, axis=0):
    return np.array([fringe(s, q*np.eye(3)[axis]) for q in PITCHES])


def resolve(rows, error):
    """Measure the two eigenvalues of each real return effect from its four flags."""
    p = np.asarray(rows)
    if (p.shape != (len(STOPS), 4) or not 0 < error < .05 or
            not np.all((-error <= p) & (p <= 1+error))):
        raise ValueError("Invalid fringe table")
    x, y, a, b = p.T
    if np.max(abs(x+y-a-b)) > 4*error:
        raise ValueError("The two mean returns disagree")
    dx, dz = (x-y)/2, (a-b)/2
    radius = np.hypot(dx, dz)
    # The light projector has negative X component when the upper is even.
    ambiguous = abs(dx) <= error
    spread = np.where(ambiguous, 0., -np.sign(dx)*radius)
    bound = (1+sqrt(2))*error + np.max(np.where(ambiguous, radius, 0))
    return [line((x+y)/2+sign*spread, bound) for sign in (1, -1)]


def read(table, error):
    if np.shape(table) != (3, len(STOPS), 4):
        raise ValueError("Require the two moving inputs and the stationary one")
    lines = [resolve(rows, error) for rows in table]
    answer = {}
    for name, (rest, x, y) in zip(("light", "heavy"), zip(*lines, strict=True), strict=True):
        v2 = (y[0]**2-x[1]**2)/2, (y[1]**2-x[0]**2)/2
        d2 = 2*x[0]**2-y[1]**2, 2*x[1]**2-y[0]**2
        if v2[0] <= 0 or d2[0] > rest[1]**2 or d2[1] < rest[0]**2:
            raise ValueError("The moving frequencies miss the stationary reading")
        answer[name] = dict(rest=rest, moving=(x, y), slope=v2,
                            inertia=(rest[0]/v2[1], rest[1]/v2[0]))
    return answer


def angle(row):
    """For the ordinary preparation the lowest frequency has the larger first return."""
    x, y, a, b = row
    if not np.all((np.asarray(row) >= -1e-10) & (np.asarray(row) <= 1+1e-10)) or x >= y:
        raise ValueError("Unresolved direction")
    return atan2(y-x, a-b)/2


def sample(s, trials=2_000_000, seed=311, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid sampling plan")
    table = rates(s)
    guard = 1e-10
    fit = read(table, guard)
    error = sqrt(log(2*table.size/risk)/(2*trials))+guard
    hits = np.random.default_rng(seed).binomial(trials, np.clip(table, 0, 1))
    return dict(seed=seed, trials=trials, risk=risk, hits=hits.tolist(), ideal=fit,
                sampled=read(hits/trials, error))
