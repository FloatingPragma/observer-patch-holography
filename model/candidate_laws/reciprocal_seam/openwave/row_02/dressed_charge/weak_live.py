"""Simultaneous exchange and electric work with one or two moving lowers."""

from functools import cache
import json
from math import log, sqrt

import numpy as np
from scipy.sparse import diags, eye
from scipy.special import jv

from model.candidate_laws.reciprocal_seam.electric import repair_terms
from . import weak_flight as f

ROTATION = np.array([3, 2, 1, 0, 5, 4, 7, 6, 10, 11, 8, 9])
SEED = 79044661258035
TRIALS = 2**55
TIME = 128
SRC = f.INDEX[tuple(np.array(f.w.WORDS).T)]
DST = f.INDEX[tuple((12+ROTATION[np.array(f.w.WORDS)]).T)]
o = f.p.o
RETURN = (1553752996, 1553753016, 1553752968, 1553752644, o.H,
          1553752691, 1553752689, 1553752666)


def launch(n):
    """One D uniformly over the thirty slots. Stage V,D,D at H."""
    f.threshold.p.check_opening()
    sites, edges, *_ = o.layout()
    links = {frozenset((sites[i], sites[j])) for i, j in edges}
    if not all(frozenset((i, j)) in links for i, j in zip(RETURN, RETURN[1:])):
        raise ValueError("Check fixed return")
    if n not in (1, 2):
        raise ValueError("Expected one or two lowers")
    e, rate = 3*(n-1), 1/30
    for (a, b), left in zip(((6, 0), (0, 6), (0, 6)), (n+3, 6-n, n+3), strict=True):
        keep = [t for t in repair_terms(a, b, e) if t.left == left and t.collar is not None]
        if len(keep) != 2 or keep[0].flux != keep[1].flux:
            raise ValueError("Check both coins")
        e = keep[0].flux
        rate *= sum(float(t.amplitude)**2 for t in keep)
    if e != 0:
        raise ValueError("Unbalanced H")
    r, accepted = f.threshold.z.intermediate()
    # The vacancy cost here has no competing D among the remaining sites.
    low = f.w.select(sqrt(2)*f.threshold.p.issued(0, r))[2][0]
    v = f.w.chamber()[2]@low/sqrt(66)
    return float(rate*accepted*(v@v)), v/np.linalg.norm(v)


def fields(n, bias=0):
    """All five live cuts, outward at A or B. Leaf order H,C,Z,Y'."""
    if (n, bias) not in ((2, 0), (2, 3), (2, -3), (1, 0)):
        raise ValueError("Check service and backing")
    positions = f.WORDS[:, 1:] if n == 2 else f.WORDS[:, :1]
    cuts = [np.isin(positions, site).sum(axis=1) for site in (f.SIDE, *f.CELLS[2:])]
    return 3*np.column_stack(cuts)-[1.5*n+bias, 0, 0, 1.5*n-bias, 1.5*n+bias]


def electric(n, bias=0):
    extra = (len(RETURN)-1)/16 if n == 1 else 0
    return (fields(n, bias)**2).sum(axis=1)/36+extra


def propagate(h, start):
    """Chebyshev recurrence over the complete finite matrix on [0,22]."""
    m = (h/11-eye(h.shape[0])).tocsr()
    x = 11*TIME
    orders = np.arange(2*x+1)
    weights = 2*(-1j)**(orders % 4)*jv(orders, x)
    a, b = start, m@start
    out = weights[0]*a/2+weights[1]*b
    for c in weights[2:]:
        a, b = b, 2*(m@b)-a
        out += c*b
    return np.exp(-1j*x)*out


@cache
def flight(n, bias=0, bridges=5, priced=True):
    """No measurement between launch and readout. Retain every joint word."""
    _, source = launch(n)
    v = np.zeros(len(f.WORDS))
    v[SRC] = source
    k = f.generator(bridges)
    h = k+diags(electric(n, bias)) if priced else k
    return propagate(h, v)


def bounds(value, count, span=1.):
    radius = span*(sqrt(log(8192/.01)/(2*count))+1e-8)
    return [float(value-radius), float(value+radius)]


def reading(rng, n, bias=0, bridges=5, priced=True):
    rate, source = launch(n)
    v = flight(n, bias, bridges, priced)
    probability = abs(v)**2
    exact = float(abs(source@v[DST])**2)
    angular = float(np.linalg.norm(f.star.basis().T@v[DST])**2)
    all_b = float(probability[DST].sum())
    probs = np.array([exact, angular-exact, all_b-angular, 1-all_b])
    if probs.min() < -1e-12:
        raise ArithmeticError("Inconsistent terminal flags")
    kept = int(rng.binomial(TRIALS, rate))
    counts = rng.multinomial(kept, probs.clip(0, 1))
    # Independent sharp address and reciprocal bridge readings.
    nr = int(rng.binomial(TRIALS, rate))
    lowers = f.LOWERS if n == 2 else f.SINGLES-f.LOWERS
    panel = np.bincount(3*f.SINGLES+lowers, weights=probability, minlength=12)
    bank = rng.multinomial(nr, panel/panel.sum()).reshape(4, 3)
    s, l = np.indices(bank.shape)
    out = dict(terminal=[TRIALS-kept, *counts.tolist()], right=bank.tolist(),
               exact=bounds(counts[0]/kept, kept), angular=bounds(sum(counts[:2])/kept, kept),
               centre=bounds((s*bank).sum()/(3*nr), nr), charge=bounds((l*bank).sum()/nr, nr, n))
    if priced and bridges == 5:
        prices = electric(n, bias)
        k = f.generator()
        energies = {}
        for label, rows in (("start", SRC), ("end", DST), ("released", None)):
            state = v
            if rows is not None:
                state = np.zeros_like(v)
                state[rows] = source
            shots = int(rng.binomial(TRIALS, rate))
            hits = int(rng.binomial(shots, np.vdot(state, k@state).real/67))
            vals, idx = np.unique(prices, return_inverse=True)
            probs = np.bincount(idx, weights=abs(state)**2)
            hist = rng.multinomial(shots, probs/probs.sum())
            energies[label] = dict(shots=shots, odd=hits, field=hist.tolist(),
                                   exchange=bounds(67*hits/shots, shots, 67),
                                   electric=bounds(vals@hist/shots, shots, float(np.ptp(vals))))
        out.update(prices=vals.tolist(), energies=energies)
    return out


def run():
    rng = np.random.default_rng(SEED)
    return dict(seed=SEED, trials=TRIALS, time=TIME, rate=launch(2)[0],
                lower=reading(rng, 2), partner=reading(rng, 1),
                plus=reading(rng, 2, 3), minus=reading(rng, 2, -3),
                one_bridge=reading(rng, 2, bridges=1), parked=reading(rng, 2, priced=False))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
