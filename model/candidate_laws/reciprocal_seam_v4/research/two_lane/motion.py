"""Compare transport inferred at five with sightings on other copies."""

import numpy as np
from scipy.linalg import expm

from . import apparatus, counts, guide, reader

N = guide.WIDTH
AXES = np.where(np.diag(guide.GAMMA) == 1, 1, 1j)
PAIRS = np.triu_indices(N, 1)
LATER = (6, 9, 15, 26)


def disturb(filled, case):
    j = np.arange(N)
    phase = (1j)**((j*j+j//3) % 4)
    blank = filled
    released = apparatus.launch(filled, case, 2)[:N, :N]
    return [phase[:, None]*rho*phase.conj() for rho in (blank, released)]


def read(rho, rng, pairs=False):
    """Use the two output counters on independent copies for each pair."""
    x = rho.diagonal().real
    out = dict(sight=[counts.draw(rng, u) for u in x])
    if pairs:
        i, j = PAIRS
        y = (x[i]+x[j])/2
        z = (AXES[i].conj()*rho[i, j]*AXES[j]).real
        out["ports"] = [[counts.draw(rng, u) for u in y+s*z] for s in (1, -1)]
    return out


def sample(filled, case, rng):
    copies = disturb(filled, case)
    records = {}
    for t in (5, *LATER):
        u = expm(-1j*t*guide.graph())
        records[t] = [read(guide.apply(rho, u), rng, t == 5) for rho in copies]
    return records


def table(sight, ports):
    m = np.diag([counts.frequency(z) for z in sight])
    a, b = ports
    m[PAIRS] = [(counts.frequency(x)-counts.frequency(y))/2
                for x, y in zip(a, b, strict=True)]
    m.T[PAIRS] = m[PAIRS]
    return m


def rotation(dt, gain):
    """Build the real propagation directly from the three receiver comparisons."""
    a = np.zeros((N, N))
    for matching in guide.edges():
        for i, j, s in matching:
            u = 1j*AXES[i].conjugate()*AXES[j]*s
            if u.imag:
                raise ValueError("This contact needs a second setting")
            a[i, j], a[j, i] = u.real, -u.real
    return expm(dt*gain*a)


def arrival(first, dt, gain, diagonal=False):
    blank, loaded = [table(**s) for s in first]
    m = loaded-blank
    if diagonal:
        m = np.diag(np.diag(m))
    o = rotation(dt, reader.midpoint(gain))
    return np.diag(o @ m @ o.T)


def check(records, gain):
    out = []
    for t in LATER:
        blank, loaded = (np.array([counts.frequency(i) for i in x["sight"]])
                         for x in records[t])
        radius = 130*counts.ERROR+6*(t-5)*reader.half(gain)
        trials = []
        for diagonal in (False, True):
            prediction = arrival(records[5], t-5, gain, diagonal)
            error = abs(prediction-(loaded-blank))
            trials.append(dict(worst=float(error.max()), misses=int((error > radius).sum())))
        out.append(dict(count=t, allowance=radius, full=trials[0], sights=trials[1]))
    return out
