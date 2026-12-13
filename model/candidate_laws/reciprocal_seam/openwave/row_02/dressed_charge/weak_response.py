"""What part of a recoil signal moves one load with one negative charge?"""

import argparse
import json
from math import log, pi, sqrt

import numpy as np
from scipy.special import jv

from . import weak_polarization as u

c = u.c
SEED = 79044661258112
WAITS = (1, 8, 38)
SHOTS = 2**40
# One additional negative, one unit of load, both together, or a full D.
STEPS = np.array([(1, 0), (0, 1), (1, 1), (1, 2)])
GRID = np.array([(2*pi*i/3, 2*pi*j/5) for i in range(3) for j in range(5)])
HOLD = np.array([.37, -.29])


def coordinates(words):
    """Sum the four downstream excess readings relative to D at T."""
    cut = np.array([0]*12+[4]*12+[1]*3+[2]*3+[3]*3+[0, 4, 0, 4])
    x = cut[words]
    return np.column_stack((x[:, 1:].sum(axis=1)-4, x.sum(axis=1)+x[:, 3]-8))


def boundary(b):
    """Only the four path contacts change either coordinate."""
    sides = coordinates(b.words)
    rows, cols = [], []
    for i, j in c.LINKS[:4]:
        exchange = np.arange(37)
        exchange[i], exchange[j] = j, i
        dst = b.index[tuple(exchange[b.words].T)]
        take = np.flatnonzero(dst > np.arange(len(dst)))
        rows.append(take)
        cols.append(dst[take])
    i, j = np.concatenate(rows), np.concatenate(cols)
    d = sides[j]-sides[i]
    flip = (d[:, 0] < 0) | ((d[:, 0] == 0) & (d[:, 1] < 0))
    i[flip], j[flip] = j[flip], i[flip]
    d[flip] *= -1
    tags, inverse = np.unique(np.r_[i, j], return_inverse=True)
    lo, hi = np.split(inverse, 2)
    order = [np.flatnonzero(np.all(d == k, axis=1)) for k in STEPS]
    if sum(map(len, order)) != len(i):
        raise ArithmeticError("Unaccounted crossing")
    return tags, [(lo[k], hi[k]) for k in order]


def propagate(b, basis, tags, priced, *, waits=WAITS, side=0):
    """Retain exactly the rows contributing to a current or odd reading."""
    if b.energy.min() < -3 or b.energy.max() > 3:
        raise ArithmeticError("Check spectral enclosure")
    h = b.kinetic.copy()
    h.setdiag(h.diagonal()+priced*b.energy-12)
    h.data /= 15
    a = np.zeros((len(b.words), 4))
    a[b.positions(side)] = basis[:, None, :]/sqrt(12)
    r = h@a
    z = 15*np.asarray(waits)
    k = np.arange(int(1.5*max(z))+96)
    coeff = 2*(-1j)**(k[:, None] % 4)*jv(k[:, None], z)
    coeff[0] /= 2
    out = np.zeros((len(waits), len(tags), 4), complex)
    for row in coeff:
        keep = a[tags]
        for c0, data in zip(row, out, strict=True):
            if abs(c0) > 1e-18:
                data += c0*keep
        a, r = r, 2*(h@r)-a
    return out


def bills(state, pairs):
    """Mean odd probability in a four-link draw, then two half-swap readouts."""
    total = np.zeros(len(GRID))
    current = np.zeros(2)
    for d, (i, j) in zip(STEPS, pairs, strict=True):
        x, y = state[i], state[j]
        a = (np.vdot(x, x).real+np.vdot(y, y).real)/2
        total += a-(np.vdot(x, y)*np.exp(1j*GRID@d)).real
        z = y*np.exp(1j*HOLD@d)
        current += d*(np.linalg.norm(z+1j*x)**2-np.linalg.norm(x+1j*z)**2)/4
    return total/4, current

def response(odd):
    """Use only the 15 measured odd rates, independent of the held-out currents."""
    z = -8*np.exp(-1j*STEPS@GRID.T)@odd/len(GRID)
    return z, (STEPS.T*z.real)@STEPS, STEPS.T@(z*np.exp(1j*STEPS@HOLD)).imag


def observe(rng, odd, currents):
    hits = rng.binomial(SHOTS, odd)
    z, k, forecast = response(hits/SHOTS)
    bound = np.array([2., 4.])
    checks = rng.binomial(SHOTS, (1+currents/bound)/2)
    radius = sqrt(log(8192/.01)/(2*SHOTS))+1e-10
    dz = 8*radius
    dk = dz*(STEPS.T@STEPS)

    def interval(x, r):
        return np.stack((x-r, x+r), axis=-1).tolist()

    return dict(odd=hits.tolist(), real=interval(z.real, dz), imag=interval(z.imag, dz),
                curvature=interval(k, dk), unmatched=interval(k[0, 0]+k[1, 1]-2*k[0, 1], 3*dz),
                check=checks.tolist(), forecast=interval(forecast, dz*STEPS.sum(axis=0)),
                observed=interval(bound*(2*checks/SHOTS-1), 2*radius*bound))


def run(priced=True):
    rng = np.random.default_rng(SEED+int(not priced))
    b = u.book()
    tags, pairs = boundary(b)
    basis, spin = u.frame()
    start = u.launch(spin)
    rows = []
    for wait, v in zip(WAITS, propagate(b, basis, tags, priced), strict=True):
        records = [observe(rng, *bills(v@a, pairs)) for a in (start, start.conj())]
        rows.append(dict(wait=wait, direct=records[0], conjugate=records[1]))
    return dict(shots=SHOTS, priced=priced, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--park", action="store_true")
    print(json.dumps(run(not parser.parse_args().park), allow_nan=False, indent=2))
