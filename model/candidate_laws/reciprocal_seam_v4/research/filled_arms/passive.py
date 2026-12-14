"""Recover a passive guide's spectrum from fixed-load comparisons on ten holders."""

from math import asin, cos, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import WORK_PER_PHASE
from .independent import path

PHASES = np.array([1., 1j, -1., -1j])


def ports(j):
    """Four signal phases between j and the end. Reserve four other occupations."""
    if not 1 <= j < 10:
        raise ValueError("Select an interior or far holder")
    e = np.eye(10)
    signal = (e[j] + PHASES[:, None]*e[0])/sqrt(2)
    others = [i for i in range(1, 10) if i != j][:4]
    return signal, e[others]


def banks(u):
    """One matched count, five occupied inputs, total load on a single output."""
    out = np.vstack([np.eye(10)[0], *(ports(i)[0] for i in range(1, 10))])
    data = []
    for j in range(1, 10):
        signal, spectators = ports(j)
        hits = abs(out.conj() @ u @ signal.T)**2
        fixed = abs(out.conj() @ u @ spectators.T)**2
        data.append(hits + fixed.sum(axis=1, keepdims=True))
    return np.array(data)


def reconstruct(data):
    """Polarization yields U times the conjugate of its first diagonal entry."""
    table = np.asarray(data, dtype=float)
    if table.shape != (9, 37, 4) or not np.all((0 <= table) & (table <= 1)):
        raise ValueError("Supply the full set of single-port means")
    mixed = table @ PHASES
    v = np.empty((10, 10), dtype=complex)
    v[0, 1:] = mixed[:, 0]/2
    v[1:, 1:] = (mixed[:, 1:].reshape(9, 9, 4) @ PHASES.conj()).T/4
    v[1:, 0] = v[0, 1:]
    v[0, 0] = np.linalg.norm(v[:, 1])**2
    return v


def read(data, error=1e-10):
    """Read relative frequencies, with a bound per calculated mean load."""
    if not 0 < error <= 1e-5:
        raise ValueError("Specify a small positive bound per mean")
    v = reconstruct(data)
    # The norm of one column of U times its anchor is at most one.
    a = 4*error*sqrt(10)
    radius = np.hypot(40*error, a*(2+a))
    anchor = np.linalg.norm(v[:, 1])
    if not a+radius < anchor <= 1+a:
        raise ValueError("Inadequate return at the end")
    if np.linalg.norm(v-v.T) > 2*radius:
        raise ValueError("Nonreciprocal propagation")
    loss = np.linalg.norm(v.conj().T @ v - v[0, 0]*np.eye(10))
    if loss > (2+radius)*radius + sqrt(10)*a*(2+a):
        raise ValueError("Inconsistent visibility")
    values, modes = np.linalg.eig(v)
    # For normal exact V, every observed eigenvalue lies within radius of
    # an exact one. Disjoint observed disks give a bijection by counting.
    separation = abs(values[:, None]-values) + np.eye(10)
    if separation.min() <= 2*radius:
        raise ValueError("Unresolved modes")
    tolerance = asin(radius/(anchor-a))
    phases = -np.angle(values)
    ids = np.argsort(phases)
    gaps = np.diff(np.r_[phases[ids], phases[ids[0]]+2*pi])
    if gaps.max() <= pi+2*tolerance:
        raise ValueError("Unresolved half-circle for the clock")
    ids = np.roll(ids, -1-np.argmax(gaps))
    freqs = np.unwrap(phases[ids])
    # Orthonormal settings for fresh work banks even after rounding.
    matrix, _ = np.linalg.qr(modes[:, ids])
    return freqs-freqs[0], matrix, float(tolerance)


def predict(u, v, error):
    """Use only the two outer moving half-splittings."""
    if not 0 < v < u or not np.isfinite(u) or not 0 < error < 1e-4:
        raise ValueError("Need ordered, resolved frequency readings")
    x, y = [4*cos(pi*j/10)**2 for j in (1, 2)]
    g2 = (((u-error)**2-(v+error)**2)/(x-y),
          ((u+error)**2-(v-error)**2)/(x-y))
    d2 = ((v-error)**2-y*g2[1], (v+error)**2-y*g2[0])
    if min(*d2, *g2) <= 0:
        raise ValueError("No resolved positive intercept and slope")
    g = tuple(map(sqrt, g2))
    d = tuple(map(sqrt, d2))
    if not .77 < g[0] <= g[1] < .79 or d[1] >= .1:
        raise ValueError("Outside the declared exposure range")
    extra = tuple(sqrt(q+r) for q, r in zip(g2, d2, strict=True))
    inner = (extra[0]-g[1], extra[1]-g[0])
    lines = [tuple(sqrt(q+4*r*cos(pi*k/10)**2) for q, r in zip(d2, g2, strict=True))
             for k in range(1, 5)]
    # Ideal offsets from the common centre in frequency order.
    left = [(-g[1]-extra[1], -g[0]-extra[0])] + [(-h, -l) for l, h in lines]
    expected = left + [inner] + lines[::-1]
    return dict(gain=g, bulk=tuple(2*t for t in d), edge=inner, offsets=expected,
                first=tuple(x+y for x, y in zip(inner, lines[-1], strict=True)),
                paired=tuple(2*t for t in lines[-1]))


def compare(freqs, error):
    """An arbitrary offset must agree across the fitted and withheld banks."""
    if (np.shape(freqs) != (10,) or not np.isfinite(freqs).all()
            or np.min(np.diff(freqs)) <= 2*error):
        raise ValueError("Need ordered, resolved frequency readings")
    result = predict((freqs[9]-freqs[1])/2, (freqs[8]-freqs[2])/2, error)
    expected = result["offsets"]
    low = max(f-hi-2*error for f, (_, hi) in zip(freqs, expected, strict=True))
    high = min(f-lo+2*error for f, (lo, _) in zip(freqs, expected, strict=True))
    if low > high:
        raise ValueError("Held frequencies reject a common centre")
    return result


def bills(s, modes):
    """Four common spectators. Compare the other choices of the fifth input."""
    active = tuple(range(9))
    paid = []
    for j in range(4, modes.shape[1]):
        columns = [0, 1, 2, 3, j]
        entries = [s.work(modes[:, k], active) for k in columns]
        paid.append([sum(row[key] for row in entries) for key in ("field", "exchange")])
    return np.asarray(paid)/WORK_PER_PHASE


def narrowest(n, gain):
    """Smallest rms error about either bulk edge on one sublattice."""
    return 2*gain*sin(pi/(2*(n+1)))


def signals():
    """Four common spectators, the odd alternating port and its reflection."""
    basis = np.zeros((10, 6))
    k = np.arange(1, 6)
    basis[1::2, :5] = np.sin(np.outer(k, k)*pi/6)/sqrt(3)
    basis[:, 5] = basis[::-1, 4]
    return basis


def experiment(first):
    s = path(first)
    data = banks(expm(-1j*s.hamiltonian))
    frequencies, modes, error = read(data)
    predicted = compare(frequencies, error)
    work = bills(s, modes[:, :7])
    ports_paid = bills(s, signals())
    return dict(first=first, frequencies=frequencies.tolist(), phase_error=error,
                prediction=predicted, prices=work.tolist(),
                promotion=(work[1:]-work[0]).sum(axis=1).tolist(),
                reflected=ports_paid.tolist(), difference=float((ports_paid[1]-ports_paid[0]).sum()),
                rms=[narrowest(5, g) for g in predicted["gain"]])


if __name__ == "__main__":
    import json
    print(json.dumps([experiment(i) for i in (0, 1)], indent=2, allow_nan=False))
