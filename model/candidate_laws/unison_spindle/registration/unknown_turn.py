"""An unknown common triplet turn and a new common doublet phase at each contact."""
from itertools import product

import numpy as np

from . import counterflow, drift, fresh, paired_phase

DEPTH = 8
GRID = 8
N = (GRID+1)*GRID
BOUND = np.sqrt(.5*np.log(4000.*N))


def certificate(base, response, target, bits, delta):
    """One linear test of the two signs and the tangent for the absolute value."""
    w, _ = drift.contrasts(response, target-base, delta, 0.)
    norm = np.linalg.norm(w)
    if norm <= 1.e-10:
        return None
    w /= norm
    amplitude = w*response
    h = abs(amplitude[:, 0]*np.exp(-1j*delta)+amplitude[:, 1])
    h = np.maximum(h, .03*abs(w).sum(axis=1))
    intercept = np.sum(bits*w)-.5*h.sum()
    # A row with zero weight contributes zero to the entire bound.
    h[h == 0] = 1.
    return w, h, intercept


def coefficients(samples, witness):
    """Constant and first harmonic in delta. Each has degree <= 2 in x."""
    w, h, intercept = witness
    fixed, cross = [], []
    for base, response in samples:
        a, b = (w*response).T
        fixed.append(intercept-(base*w).sum()-.5*((abs(a)**2+abs(b)**2)/h).sum())
        cross.append(-(a*b.conj()/h).sum())
    return np.fft.fft(fixed)/5, np.fft.fft(cross)/5


def cover(bank, depth):
    """Enclose all passing differences over the full unknown triplet circle."""
    n = 2**depth
    keep = np.ones((n, n), bool)
    k = np.array([0, 1, 2, -2, -1])
    r = np.pi/n
    grid = -np.pi+(2*np.arange(n)+1)*r
    first = np.exp(1j*grid[:, None]*k)
    second = np.exp(-1j*grid)
    for a, b in bank:
        constant = (first@a).real
        c = first@b
        dx = (first@(1j*k*a)).real[:, None]+((first@(1j*k*b))[:, None]*second).real
        dy = (c[:, None]*second).imag
        curvature = abs(a)@(k*k)+abs(b)@((abs(k)+1)**2)
        pad = r*(abs(dx)+abs(dy))+.5*r*r*curvature
        score = constant[:, None]+(c[:, None]*second).real
        keep &= score <= BOUND+pad+1.e-6
    edges = np.flatnonzero(np.diff(np.r_[False, keep.any(axis=0), False])).reshape(-1, 2)
    return edges-n//2


def scan(pairs, bits, angles, depth=DEPTH):
    """Test the union over triplet rates. Both hands have the same rate here."""
    x0, y0 = angles
    base0, response0 = drift.design(pairs, x0)
    target = base0+(response0*np.exp(-1j*y0*(1+pairs['idle']))).real
    samples = [drift.design(pairs, x) for x in 2*np.pi*np.arange(5)/5]
    bank = []
    mesh = 2*np.pi*np.arange(GRID)/GRID
    for x in np.r_[mesh, x0]:
        base, response = drift.design(pairs, x)
        for delta in mesh:
            witness = certificate(base, response, target, bits, delta)
            if witness is not None:
                bank.append(coefficients(samples, witness))
    return cover(bank, depth)


def table(pairs, bits, angles, depth=DEPTH):
    saved = {}
    for i, j in product(range(2), repeat=2):
        take = (pairs['idle'][:, 0] == i) & (pairs['idle'][:, 1] == j)
        saved[f'{i}{j}'] = scan(pairs[take], bits[take], angles, depth)
    extra = paired_phase.difference(saved['11'], saved['00'], depth)
    return dict(phase={k:paired_phase.intervals(u, 0., depth) for k, u in saved.items()},
                matched=paired_phase.intervals(extra, 0., depth))


def compare(pairs, signs, counts, fits):
    by_law = {}
    for j, arm in enumerate(fresh.ARMS):
        by_law[arm] = {}
        for name, take in counterflow.groups(pairs):
            by_law[arm][name] = table(pairs[take], signs[take, :, j], fits[arm]['angles'][:2])
    return dict(pairs=counts['pairs'], depth=DEPTH, tests=N, tables=by_law)


if __name__ == '__main__':
    counterflow.run(__doc__, compare)
