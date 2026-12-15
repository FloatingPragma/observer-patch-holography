"""Compare charged and neutral curvature using long one-axis fringes."""

from math import acos, ceil, floor, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from ..charged_ring import frames, spin
from ..internal_charge.balance import supply
from ..internal_charge.contacts import port
from ..internal_charge.tree import Tree
from .guide import Guide

STOPS = sorted({2**k+j for k in range(13) for j in (0, 1)})


def fringe(s, axis=0):
    """Use one unfilled replica. Compare every input against a parked copy."""
    if abs(s.price-s.store) > 1e-12:
        raise ValueError("The reference needs matched electric bills")
    tables = []
    for angle in (pi/2, pi):
        x = port(angle*np.eye(3)[axis], s.dim == 10)
        h = x.conj().T @ (s.h @ x)
        if np.linalg.norm(s.h @ x-x @ h) > 1e-10:
            raise ValueError("The four-route return leaks")
        # A matched code at the store has the common route price.
        if s.dim == 10:
            code = frames.code()[0][:, 0]
            common = np.vdot(code, spin.energy() @ code).real
        else:
            common = 0.
        price = s.store+s.cost+sum(supply(0))+common
        step = expm(-1j*(h-price*np.eye(4)))
        # Retain all return modes. The two paths interfere even if some
        # of the active amplitude reaches an orthogonal outgoing port.
        flags = [np.linalg.norm(np.eye(4)+np.linalg.matrix_power(step, t))**2/16 for t in STOPS]
        tables.append(flags)
    return np.array(tables)


def line(data, error):
    """Intersect the two inverse-cosine branches at every integer stop."""
    ranges = [(0., pi)]
    for t, p in zip(STOPS, data, strict=True):
        a = acos(min(1., 2*(p+error)-1))
        b = acos(max(-1., 2*(p-error)-1))
        kept = []
        for lo, hi in ranges:
            for x, y in ((a, b), (-b, -a)):
                start = ceil((t*lo-y)/(2*pi))
                stop = floor((t*hi-x)/(2*pi))
                for n in range(start, stop+1):
                    kept.append((max(lo, (x+2*pi*n)/t), min(hi, (y+2*pi*n)/t)))
        ranges = []
        for lo, hi in sorted(kept):
            if lo > hi:
                continue
            if ranges and lo <= ranges[-1][1]:
                ranges[-1] = ranges[-1][0], max(ranges[-1][1], hi)
            else:
                ranges.append((lo, hi))
    if len(ranges) != 1:
        raise ValueError("Missing or ambiguous frequency")
    return ranges[0]


def read(table, error):
    records = np.asarray(table)
    if (records.shape != (2, len(STOPS)) or not 0 < error < .1
            or not np.all((-error <= records) & (records <= 1+error))):
        raise ValueError("Invalid fringe records")
    x, y = [line(row, error) for row in records]
    v2 = (y[0]**2-x[1]**2)/2, (y[1]**2-x[0]**2)/2
    d2 = 2*x[0]**2-y[1]**2, 2*x[1]**2-y[0]**2
    if v2[0] <= 0 or d2[1] < 0:
        raise ValueError("Inconsistent one-axis readings")
    return dict(speed=tuple(map(sqrt, v2)), energy=(sqrt(max(0., d2[0])), sqrt(d2[1])))


def sample(trials=100_000, seed=311, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    guard = 1e-10
    error = sqrt(log(2*4*2*len(STOPS)/risk)/(2*trials))+guard
    result = dict(stops=STOPS, trials=trials, seed=seed, risk=risk)
    for name, signed in (("loss", False), ("signed", True)):
        cases = {}
        for label, stock in (("upper", 4), ("lower", 5)):
            rates = fringe(Guide(Tree(spacing=7, stock=stock), signed=signed, full=True))
            ideal = read(rates, guard)
            hits = rng.binomial(trials, np.clip(rates, 0, 1))
            cases[label] = dict(ideal=ideal, sampled=read(hits/trials, error), hits=hits.tolist())
        result[name] = cases
    return result
