"""Price the complete complementary pair after the sending chamber recovers its blank."""

from fractions import Fraction
from functools import cache
import json
from math import pi, sqrt

import numpy as np
from scipy.sparse import coo_matrix

from . import weak_return as r

f, s = r.f, r.survey
SEED = 79044661258058
BLOCKS = 8192
TRIALS = BLOCKS*r.TRIALS
KEEP = np.flatnonzero(~np.isin(r.WORDS, [24, 25, 28, 29]).any(axis=1))
EDGES = tuple(f.p.BRIDGES[i] for i in [0, 3, 4])
SRC = np.searchsorted(KEEP, r.SRC)
DST = np.searchsorted(KEEP, r.DST)
# Only AB, AZ and BY' vary during the release. All are electric thirds.
FIELDS = 3*r.CUTS[KEEP][:, [0, 3, 4]]-[4.5, 3, 4.5]
PRICE = (FIELDS**2).sum(axis=1)/36


def supports():
    """External circulation and colour terminals. Positive signs point from x to y."""
    o = f.p.o
    _, _, rr, right, h, left, ll, y = r.live.RETURN
    contacts = ((y, ll, 1.5), (ll, left, 1.5), (left, h, 13.5),
                (rr, right, 6), (right, h, 18))
    sites, edges, *_ = o.layout()
    supply = {}
    for x, z, value in contacts:
        if tuple(sorted((sites.index(x), sites.index(z)))) not in edges:
            raise ValueError("Missing external backing")
        supply[x] = supply.get(x, 0)+value
        supply[z] = supply.get(z, 0)-value
    if supply != {y: 1.5, ll: 0, left: 12, h: -31.5, right: 12, rr: 6}:
        raise ValueError("Check external flux")
    return contacts


def launch():
    """A and H each need their single exceptional label at slot 2."""
    supports()
    rate, v = r.launch(Fraction(3, 2))
    return rate/12, v[KEEP]


@cache
def generator():
    rows, cols = map(np.concatenate, zip(*(r.swap(*e) for e in f.p.CENTRE+EDGES), strict=True))
    h = coo_matrix((np.full(len(rows), -.5), (rows, cols)),
                   (len(r.WORDS), len(r.WORDS))).tocsr()[KEEP, :][:, KEEP]
    h.setdiag(PRICE-h.sum(axis=1).A.ravel())
    return h


@cache
def flight():
    return r.evolve(generator(), launch()[1], r.TIME)


def endpoints():
    """Unnormalized B triple, and H's three holes in complementary order."""
    return flight()[DST].sum(axis=1)/sqrt(12), f.threshold.z.three_sharp()


@cache
def spectra():
    # Keep every price in the odd type-four weak doublet on each side.
    energies = s.lines()[0]
    result = []
    for z in endpoints():
        weights = s.measure(z)[:, 0]
        # Include every computed term above roundoff and bound the dropped mass.
        keep = weights > 1e-22
        if weights[~keep].sum() > 1e-18*weights.sum():
            raise ArithmeticError("Unresolved frequency weight")
        result.append((energies[keep], weights[keep]/weights.sum(), float(weights.sum())))
    return result


def joint(gain):
    """Spectral distribution of a single common wait. No two local price measurements."""
    (x, p, _), (y, q, _) = spectra()
    if gain == (0, 0):
        return np.zeros(1), np.ones(1)
    if not gain[1]:
        return x*gain[0], p
    if not gain[0]:
        return y*gain[1], q
    values = (gain[0]*x[:, None]+gain[1]*y).ravel()
    return values, np.outer(p, q).ravel()


def detector(values, weights):
    output = np.zeros(s.N)
    for value, weight in zip(values, weights, strict=True):
        output += weight*s.kernel(value*s.N/(32*pi))
    if abs(output.sum()-1) > 1e-10:
        raise ArithmeticError("Incomplete joint response")
    return output/output.sum()


def starts(rng):
    rate, _ = launch()
    batches = rng.binomial(r.TRIALS, rate, size=BLOCKS)
    launches = int(batches.sum())
    blank = int(rng.binomial(batches, float(np.linalg.norm(endpoints()[0])**2)).sum())
    b, h = spectra()
    good_b = int(rng.binomial(blank, b[2]/np.linalg.norm(endpoints()[0])**2))
    good_h = int(rng.binomial(good_b, h[2]))
    return [TRIALS-launches, launches-blank, blank-good_b, good_b-good_h, good_h]


def scan(rng, gain, calibration):
    counts = starts(rng)
    n = counts[-1]
    bank = rng.multinomial(n, detector(*joint(gain)))
    i, bracket, floor = s.peak(bank, n)
    delta = s.z.p.difference(bracket, calibration["zero"])
    width = np.array(s.z.p.difference(calibration["eight"], calibration["zero"]))/8
    if min(delta) < 0 or min(width) <= 0:
        raise ValueError("Invalid clock scale")
    hits = int(bank[np.arange(i-s.WINDOW, i+s.WINDOW+1) % s.N].sum())
    return dict(stages=counts, centre=i, hits=hits, floor=floor,
                price=[delta[0]/width[1], delta[1]/width[0]])


def switching(rng):
    """Measure the three edges changed on opening and closure, with no price selection."""
    rate, initial = launch()
    banks = []
    for state in (initial, flight()):
        n = int(rng.binomial(r.TRIALS, rate))
        # Fixed complement does not change any active swap.
        full = np.zeros(len(r.WORDS), dtype=state.dtype)
        full[KEEP] = state
        odd = 0.
        for edge in EDGES:
            a, b = r.swap(*edge)
            valid = np.isin(a, KEEP)
            odd += np.linalg.norm(full[a[valid]]-full[b[valid]])**2/4
        hits = int(rng.binomial(n, odd/3))
        m = int(rng.binomial(r.TRIALS, rate))
        values, inv = np.unique(PRICE, return_inverse=True)
        rates = np.bincount(inv, abs(state)**2)
        hist = rng.multinomial(m, rates/rates.sum())
        banks.append(dict(even_odd=[n-hits, hits], work=f.interval(3*hits/n, n, 3),
                          prices=values.tolist(), counts=hist.tolist(),
                          field=f.interval(float(values@hist/m), m, float(np.ptp(values)))))
    return banks


def run():
    rng = np.random.default_rng(SEED)
    calibration = {}
    for key, price in (("zero", 0), ("eight", 8)):
        bank = rng.multinomial(r.TRIALS, s.kernel(price*s.N/(32*pi)))
        calibration[key] = s.peak(bank, r.TRIALS, single=True)[1]
    result = {}
    for label, weights in (("B", (1, 0)), ("H", (0, 1)), ("both", (1, 1)),
                           ("half_H", (1, .5))):
        result[label] = scan(rng, weights, calibration)
    # Copy the division of the wait. The angular flags survive, but the
    # frequency register sees a uniform distribution.
    count = starts(rng)
    marked = rng.multinomial(count[-1], np.full(s.N, 1/s.N))
    return dict(seed=SEED, trials=TRIALS, standards=calibration, rows=result,
                switching=switching(rng), half_pair=[p/2 for p in result["both"]["price"]],
                marked=dict(stages=count, maximum=int(marked.max())))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
