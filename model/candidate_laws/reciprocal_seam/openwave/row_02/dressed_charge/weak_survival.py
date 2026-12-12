"""A single comparison at B and Y' distinguishes the two minimum-price inventories."""

from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
import json
from math import expm1, log, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, DOUBLE, VACANT, repair_terms, swap_term,
)
from . import weak_flight as flight, weak_orbital as w

SEED = 79044661258104
SHOTS = 2**30
ATTEMPTS = 2**15
MOUTH, LEAF = 1, 12
BRIDGE = (MOUTH, LEAF)
EDGES = tuple(flight.p.cur.EDGES)+(BRIDGE,)
BASE = Fraction(-9, 2)
DL = tuple(permutations(range(13), 2))
ULL = tuple((u, j, k) for u in range(13) for j, k in combinations(range(13), 2)
            if u not in (j, k))
UPPER, LOWER = 4, 5


def contact(word):
    """The two displayed stocks and B's outward electric reading in thirds."""
    letters = (DOUBLE, LOWER) if len(word) == 2 else (UPPER, LOWER, LOWER)
    by_site = dict(zip(word, letters, strict=True))
    a, b = (by_site.get(i, VACANT) for i in BRIDGE)
    return a, b, BASE-CHARGE_THIRDS[b]


def twice(words, gain=1, edges=EDGES):
    """Twice the simultaneous exchange and electric cost relative to the closed field."""
    index = {x: j for j, x in enumerate(words)}
    sites = np.array(words)
    rows, cols = [], []
    for i, j in edges:
        p = np.arange(13)
        p[i], p[j] = j, i
        moved = p[sites]
        moved[:, 1:].sort(axis=1)
        dest = np.array([index[tuple(x)] for x in moved])
        active = np.flatnonzero(dest != np.arange(len(words)))
        rows.extend(active)
        cols.extend(dest[active])
    k = coo_matrix((-np.ones(len(rows), dtype=np.int64), (rows, cols)),
                   (len(words),)*2).tocsr()
    k.setdiag(-k.sum(axis=1).A.ravel())
    diagonal = []
    for word in words:
        a, b, e = contact(word)
        swapped = swap_term(a, b, e)
        if swapped.flux != BASE-CHARGE_THIRDS[a]:
            raise ArithmeticError("Inconsistent cut after exchange")
        difference = (e**2-BASE**2)/18
        if difference.denominator != 1:
            raise ArithmeticError("Recheck electric price")
        diagonal.append(int(difference))
    h = gain*k
    h.setdiag(h.diagonal()+diagonal)
    return h


@cache
def apparatus():
    """Unnormalized integer lifts, strict flag and two signed output orders."""
    if (1553752667, MOUTH, 1553752666, 2) not in flight.p.GATES:
        raise ValueError("Check B to Y' booking")
    incoming = np.zeros((len(DL), 66), dtype=np.int64)
    outgoing = np.zeros((len(ULL), 66), dtype=np.int64)
    issued = np.zeros_like(outgoing)
    index = {word: i for i, word in enumerate(ULL)}
    outgoing[[index[x] for x in w.WORDS]] = w.chamber()[2]
    strict = np.zeros(len(DL), dtype=bool)
    for i, (d, l) in enumerate(DL):
        terms = repair_terms(*contact((d, l)))
        strict[i] = terms[0].collar is not None
        if LEAF in (d, l):
            continue
        col = w.PAIRS.index(tuple(sorted((d, l))))
        incoming[i, col] = 1
        if strict[i]:
            for t in terms:
                # The two collars give identical normalized columns. Keep one
                # with its restored norm. The resulting lift has divisor 2.
                if t.collar[0] == 0:
                    u, lower = BRIDGE if t.left == UPPER else BRIDGE[::-1]
                    row = index[u, *sorted((l, lower))]
                    issued[row, col] = int(2*t.amplitude)
    return incoming, outgoing, strict, issued


def pair():
    h, c, _ = w.chamber()
    p = (c+(10*c-h@c)/sqrt(10))/60
    return np.linalg.eigh(p)[1][:, -4:]


def quiet(gain=1, edges=EDGES):
    """No strict service in n attempts, with half a neutral exposure between them."""
    incoming, _, strict, _ = apparatus()
    start = incoming@pair()/sqrt(2)
    step = expm(-.25j*twice(DL, gain, edges).toarray())
    step[:, strict] = 0
    effects = {}
    for n in (1, 8, 64, 256, 1024, ATTEMPTS):
        end = np.linalg.matrix_power(step, n)@start
        effects[n] = end.conj().T@end
    return effects


def transfer(gain=1, edges=EDGES, *, mark=False):
    """One strict service, one exposure of length eight and the full U,L,L line at B."""
    _, outgoing, _, issued = apparatus()
    p = pair()
    end = outgoing@p/sqrt(66)
    start = issued@p/2
    orders = (np.array(ULL)[:, :1] == LEAF)
    inputs = [orders*start, (~orders)*start] if mark else [start]
    h = twice(ULL, gain, edges)
    maps = [end.T@expm_multiply(-4j*h, x) for x in inputs]
    return sum(t.conj().T@t for t in maps)


def sample(rng, effect):
    """Control bank, uniform angular mixture at the input."""
    values = np.linalg.eigvalsh(effect)
    n = int(rng.binomial(SHOTS, float(values.mean())))
    return dict(counts=[SHOTS-n, n], range=[float(values[0]), float(values[-1])])


def receiver(rng):
    """Repeats the accepted delivery. All occupied moving positions are singles."""
    from . import weak_return as delivery

    weight, v = delivery.reception()
    line = delivery.f.star.basis().T@v
    rate = delivery.launch()[0]*weight*float(np.vdot(line, line).real)
    n = int(rng.binomial(delivery.TRIALS, rate, size=256).sum())
    if not n:
        raise ValueError("No line received")
    strict = [repair_terms(*contact(x))[0].collar is not None for x in ULL]
    if any(strict):
        raise ArithmeticError("A service fired on singles")
    # The least eigenvalue applies to any unknown direction on the rival copy.
    limit = -expm1(log(.005)/n)
    return dict(missed=256*delivery.TRIALS-n, quiet=n, strict=0,
                first_upper=limit/(1/12-sqrt(2)/20), repeated_upper=limit*4000/3999)


def run():
    rng = np.random.default_rng(SEED)
    controls = {}
    for key, gain in (("unit", 1), ("half", .5)):
        controls[key] = dict(quiet={n: sample(rng, q) for n, q in quiet(gain).items()},
                             return_to_line=sample(rng, transfer(gain)))
    return dict(seed=SEED, shots=SHOTS, services=ATTEMPTS, controls=controls,
                copied_field=sample(rng, transfer(mark=True)), receiver=receiver(rng))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
