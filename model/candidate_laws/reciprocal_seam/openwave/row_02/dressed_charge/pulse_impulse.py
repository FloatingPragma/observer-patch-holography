"""Separate a pulse's immediate impulse response from the energy of its supports."""

import json
from math import log, sin, sqrt

import numpy as np

from . import impulse, pulse_recoil as pulse

SHOTS = pulse.SHOTS
KICK = .5
# Each setting uses a clock (six signs), two populations, two Fourier means,
# three impulse tests, and six signs with a known reference offset.
EPS = sqrt(2*log(2*len(pulse.CASES)*19/.01)/SHOTS)+1e-10
OFFSET = 1/32


def store():
    """Check all terms after erasing the upper at its measured seat."""
    path, edges, start, word, _ = pulse.arm.two_stock()
    src = pulse.arm.source
    held = src.launches(False, True)[0].labels
    charges = np.asarray(src.Q)
    # A transposition returns all intermediate labels. Its sharp link totals
    # are fixed by the endpoint charges. Check the entire itinerary is booked.
    for i, site in enumerate(path):
        route = src.transpose((2682, *path[:i+1]))
        if any((a, b) not in edges and (b, a) not in edges for a, b in route):
            raise ValueError("Missing storage contact")
        for j in range(len(path)):
            if j == i:
                continue
            trial = word.copy()
            trial[path[0]] = trial[path[1]] = 0
            trial[path[j]], trial[site] = src.L, src.U
            if charges[trial[site]] != charges[trial[2682]]:
                raise ValueError("Storage would move charge")
            trial[site], trial[2682] = trial[2682], trial[site]
            trial[path[j]], trial[path[0]] = trial[path[0]], trial[path[j]]
            if trial != held:
                raise ValueError("The charged packet would see different supports")
    return src.cuts(edges, start, held)


def halves(state, phase):
    """Choose one of two disjoint matchings. A singleton gets a fair sign."""
    a = phase[:, None]*state
    total = np.zeros(3)
    for parity in (0, 1):
        left = np.arange(parity, pulse.N-1, 2)
        b, c = a[left], a[left+1]
        # At a half-exchange the two summed probabilities read the bond current.
        plus = np.linalg.norm(c+1j*b)**2/2
        minus = np.linalg.norm(b+1j*c)**2/2
        idle = np.linalg.norm(a[[0, -1]])**2 if parity else 0.
        total += np.array([plus, minus, idle])/2
    if abs(sum(total)-1) > 1e-10:
        raise ArithmeticError("Missing endpoints")
    return total


def clock_signs(v, offset, rng):
    q = pulse.quadratures(v)
    z = (q[0]+1j*q[1])*np.exp(-1j*offset*np.arange(1, pulse.ORDER+1)/3)
    return rng.binomial(SHOTS, (1+z.imag)/2).tolist()


def acquire(r, h, seed):
    _, v = pulse.flight(r, h)
    rng = np.random.default_rng(seed)
    hist = rng.multinomial(SHOTS, pulse.fourier(v))
    populations = rng.binomial(SHOTS, [np.linalg.norm(v[pulse.END])**2,
                                       np.linalg.norm(v[1::2])**2])
    ref = impulse.pulse(9)
    kicks = [rng.multinomial(SHOTS, halves(v, impulse.pulse(n)*ref.conj())).tolist()
             for n in (0, 9, 18)]
    return dict(hist=hist.tolist(), populations=populations.tolist(), kicks=kicks,
                base=clock_signs(v, 0., rng), shifted=clock_signs(v, OFFSET, rng))

def recover(counts, even, odd):
    """Use only the banked records and the two separately measured sharp cut totals."""
    arrays = [np.asarray(counts[n]) for n in ("hist", "populations", "kicks", "base", "shifted")]
    for arr, shape in zip(arrays, ((132,), (2,), (3, 3), (6,), (6,)), strict=True):
        if (arr.shape != shape or arr.dtype.kind not in "iu"
                or arr.min() < 0 or arr.max() > SHOTS):
            raise ValueError("Invalid bank")
    hist, pop, kicks, base, shifted = arrays
    if hist.sum() != SHOTS or np.any(kicks.sum(axis=1) != SHOTS):
        raise ValueError("Incomplete bank")
    b, o = pop/SHOTS
    if o <= EPS/2:
        raise ValueError("Unresolved odd population")
    a = hist@np.cos(pulse.P)/SHOTS
    v = hist@np.sin(pulse.P)/SHOTS
    j = (kicks[:, 0].astype(float)-kicks[:, 1])/SHOTS
    angles = np.array([-KICK, 0, KICK])
    check = j-(v*np.cos(angles)+a*np.sin(angles))
    slope = (j[2]-j[0])/(2*sin(KICK))
    c, _ = pulse.clock_coefficients()
    delta = (even-odd)/36
    error = (sum(abs(c))+1.25)*EPS+1e-8

    def residual(data):
        t = -c@(2*data/SHOTS-1)+a+b/2
        return float(t+o*delta)

    t = residual(base)-o*delta
    cost = [(-t+x*error)/(o+y*EPS/2) for x in (-1, 1) for y in (-1, 1)]
    return dict(inverse=slope, inverse_error=EPS/sin(KICK), from_positions=a,
                mismatch=float(max(abs(check))), mismatch_error=(1+sqrt(2))*EPS,
                odd=o, field=(min(cost), max(cost)), extra=residual(base),
                shifted=residual(shifted), extra_error=error+abs(delta)*EPS/2)


def run():
    store()
    squares = pulse.arm.source.squares(False, True)
    if squares != squares[:2]*(pulse.N//2):
        raise ValueError("Not a two-setting support")
    rows = []
    for i, (r, h) in enumerate(pulse.CASES):
        counts = acquire(r, h, 26612682+i)
        rows.append(dict(r=r, contact=h, counts=counts, **recover(counts, *squares[:2])))
    return rows


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False))
