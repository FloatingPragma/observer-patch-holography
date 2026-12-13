"""A common spectral floor and a current test of the two minimal charge inventories."""

from itertools import combinations, combinations_with_replacement
import json
from math import comb, sqrt

import numpy as np
from sympy import Matrix

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from . import weak_angular as angular, weak_return as delivery

SEED = 79044661258057
TRIALS = 2**35


def partitions(size, limit):
    if not size:
        yield ()
    for part in range(1, min(size, limit)+1):
        for rest in partitions(size-part, part):
            yield (part, *rest)


def representative(shape):
    image = []
    for length in shape:
        start = len(image)
        image.extend([*range(start+1, start+length), start])
    return image


def cycles(image):
    seen = set()
    parts = []
    for i in range(len(image)):
        if i not in seen:
            first = len(seen)
            while i not in seen:
                seen.add(i)
                i = image[i]
            parts.append(len(seen)-first)
    return tuple(sorted(parts, reverse=True))


def classes(n):
    """Convolve the coefficients of a central sum with sum(I - transposition)."""
    shapes = list(partitions(n, n))
    index = {x: j for j, x in enumerate(shapes)}
    cost = comb(n, 2)*np.eye(len(shapes), dtype=np.int64)
    for row, shape in enumerate(shapes):
        image = representative(shape)
        for i, j in combinations(range(n), 2):
            image[i], image[j] = image[j], image[i]
            cost[row, index[cycles(image)]] -= 1
            image[i], image[j] = image[j], image[i]
    return shapes, cost


def invariant_sets(shape, k):
    """Coefficient of t^k in the product of 1+t^length over all cycles."""
    counts = [1]+[0]*k
    for length in shape:
        for i in range(k, length-1, -1):
            counts[i] += counts[i-length]
    return counts[k]


def universal():
    shapes, cost = classes(12)
    roots = sorted(map(int, Matrix(cost).eigenvals()))
    unit = np.eye(len(cost), dtype=np.int64)[shapes.index((1,)*12)]
    if angular.polynomial(cost, roots, unit).any():
        raise ArithmeticError("Incomplete annihilator")
    g2, g4 = (np.array([invariant_sets(s, k) for s in shapes]) for k in (2, 4))
    g3 = np.array([comb(s.count(1), 3) for s in shapes])
    columns = np.column_stack((unit, 18*g3+5*g4, g2))
    factors = {}
    for value in roots:
        if value >= 40:
            continue
        base, selected, pair = angular.polynomial(cost, [r for r in roots if r != value], columns).T
        if not base[0]:
            raise ArithmeticError("Missing sector")
        gain = selected[0]//base[0]
        if gain <= 0 or not np.array_equal(selected, gain*base):
            raise ArithmeticError("Low sector escapes the two samples")
        if value == 22 and not np.array_equal(pair, 8870400*base):
            raise ArithmeticError("Check pair reconstruction")
        factors[value] = gain
    return dict(classes=len(shapes), roots=roots, factors=factors)


def charges():
    """Enumerate all seven-letter inventories at the two observed totals."""
    load = (0, 1, 1, 1, 1, 1, 2)
    return [word for length in (2, 3) for word in combinations_with_replacement(range(1, 7), length)
            if sum(load[x] for x in word) == 3 and sum(CHARGE_THIRDS[x] for x in word) == -6]


def pair_currents():
    """One D and one L in the symmetric pair image. Both contribute to the current."""
    w = angular.w
    h, c, _ = w.chamber()
    low = (c+(10*c-h@c)/sqrt(10))/60
    basis = np.linalg.eigh(low)[1][:, -4:]
    pairs = np.array(w.PAIRS)
    charged = (pairs[:, :, None] == np.arange(12)).any(axis=1).astype(int)
    out = np.zeros((4, 66, 4))
    meter = delivery.moment
    for (i, j), row in zip(meter.cur.EDGES, meter.rows().T/sqrt(30), strict=True):
        perm = np.arange(12)
        perm[i], perm[j] = j, i
        dest = [w.PAIRS.index(tuple(sorted(p))) for p in perm[pairs]]
        dark = (charged[:, i]-charged[:, j])[:, None]*basis[dest]
        out += row[:, None, None]*dark
    return basis.T@out


def infer(counts, rates):
    """Allowed fraction of D,L in arbitrary mixtures of the two copies."""
    miss, hit = counts
    x, y = rates
    if min(miss, hit) < 0 or miss+hit == 0 or not 0 <= x < y <= 1:
        raise ValueError("Check accepted bank and ordered standards")
    lo, hi = delivery.f.interval(hit/(miss+hit), miss+hit)
    if lo > y or hi < x:
        raise ValueError("Both copies excluded")
    return [max(0., (lo-x)/(y-x)), min(1., (hi-x)/(y-x))]


def delivered(rng, op, rates):
    """Reproduce B's received, low-doublet bank before exposing the test edge."""
    weight, v = delivery.reception()
    line = delivery.f.star.basis().T@v
    rate = delivery.launch()[0]*weight*float(np.vdot(line, line).real)
    starts = int(rng.binomial(delivery.TRIALS, rate, size=256).sum())
    hits = int(rng.binomial(starts, float(np.linalg.norm(op@line)**2/np.linalg.norm(line)**2)))
    counts = [starts-hits, hits]
    return dict(trials=256*delivery.TRIALS, counts=counts, pair=infer(counts, rates))


def run():
    rng = np.random.default_rng(SEED)
    slow = (10+7*sqrt(2)-2*sqrt(5)+7*sqrt(10))/60
    rates = [(slow*factor)**2/60 for factor in (9/11, 1)]
    active = [delivery.currents()[0], pair_currents()[0]]
    output = {}
    for label, amount in (("three_singles", 0.), ("pair_input", 1.), ("equal", .5)):
        # Unobserved input direction in each copy. Use the actual charge swaps.
        probability = sum(weight*np.linalg.norm(op)**2/4
                          for weight, op in zip([1-amount, amount], active, strict=True))
        hits = int(rng.binomial(TRIALS, probability))
        counts = [TRIALS-hits, hits]
        output[label] = dict(counts=counts, pair=infer(counts, rates))
    return dict(seed=SEED, trials=TRIALS, full=universal(), labels=charges(),
                calibrated=rates, controls=output, receiver=delivered(rng, active[0], rates))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
