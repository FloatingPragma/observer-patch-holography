"""Predict charge coincidences using four one-charge detector banks on the same star."""

from functools import cache
from itertools import combinations
import json
from math import log, sqrt

import numpy as np

from . import weak_reference as m
from . import weak_return as r

SEED = 79044661258060
EDGES = (1, 2, 3)
PAIRS = tuple(combinations(range(4), 2))
SNAPSHOTS = (4, 8, 16)
STEP = .5


def charges(word):
    return tuple(i for i, x in enumerate(word) if x == 4)


@cache
def register(n):
    """Complete survivor words, including every remaining blank order."""
    if n not in (1, 2):
        raise ValueError("Check number of insertions")
    return tuple(sorted({tuple(4 if x in used else x for x in perm)
                         for used in combinations((0, 1), n) for perm in m.ORDER}))


def insert(n, odd):
    """Use actual insertion rows. Retain all unconsumed words coherently."""
    words = register(n)
    v = np.zeros(len(words), complex)
    for perm, value in zip(m.ORDER, m.reference(odd), strict=True):
        if perm[1] > 1 or (n == 2 and perm[2] > 1):
            continue  # Both axial inputs are dark.
        post = list(perm)
        for i in range(1, n+1):
            value *= m.branch(i-1)[perm[i]]
            post[i] = 4
        v[words.index(tuple(post))] += value
    return v


@cache
def swap(n, i, j):
    words = register(n)
    order = np.arange(4)
    order[i], order[j] = j, i
    return np.array([words.index(tuple(np.array(word)[order])) for word in words])


def field(n, match=True):
    """During one-charge calibration give H's link three exposures instead of one."""
    def value(word):
        pos = charges(word)
        extra = 0.
        if match and n == 1:
            f = m.electric(n, pos)[m.o.H, m.o.A]
            extra = 2*f*f/36
        return m.price(n, pos)+extra
    return np.array([value(word) for word in register(n)])


def pulse(n, v, leaf, tau=STEP):
    difference = v-v[swap(n, 0, leaf)]
    return v+.5*np.expm1(-1j*tau)*difference


def counts(n, v):
    """Trace out the whole internal word at fixed charge reports."""
    keys = tuple(combinations(range(4), n))
    out = np.zeros(len(keys))
    for word, a in zip(register(n), v, strict=True):
        out[keys.index(charges(word))] += abs(a)**2
    return out


def evolution(n, steps, odd=True, match=True, arm="B"):
    v = insert(n, odd)
    if n == 1 and arm != "B":
        other = v[swap(1, 1, 2)]
        if arm == "H":
            v = other
        else:
            v = (v+{"real": 1, "imag": 1j}[arm]*other)/2
    rate = float(np.vdot(v, v).real)
    v /= sqrt(rate)
    drift = np.exp(-1j*STEP*field(n, match))
    for _ in range(steps):
        v *= drift
        for leaf in EDGES:
            v = pulse(n, v, leaf)
    return rate, counts(n, v)


def dephased(steps):
    """Copy the measured position after each exposure and keep all parity outcomes."""
    p = counts(2, insert(2, True))
    p /= p.sum()
    for _ in range(steps):
        for leaf in EDGES:
            perm = np.arange(4)
            perm[0], perm[leaf] = leaf, 0
            moved = [PAIRS.index(tuple(sorted(perm[list(x)]))) for x in PAIRS]
            p = p+np.sin(STEP/2)**2*(p[moved]-p)
    return p


def bank(rng, rate, prob):
    n = int(rng.binomial(m.SHOTS, rate))
    if n == 0 or abs(prob.sum()-1) > 1.e-11:
        raise ValueError("Check routing or preparation")
    hits = rng.multinomial(n, prob/prob.sum())
    return dict(failures=m.SHOTS-n, hits=hits.tolist())


def rates(record):
    values = np.array(record["hits"])
    n = int(values.sum())
    if not n or n+record["failures"] != m.SHOTS:
        raise ValueError("Incomplete bank")
    return values/n, sqrt(log(8192/.01)/(2*n))+1.e-10


def forecast(banks):
    """Use only the four one-charge count histograms. No two-charge input."""
    (b, e), (h, f), (a, g), (d, l) = (rates(banks[x]) for x in ("B", "H", "real", "imag"))
    mean = (b+h)/2
    x, y = a-mean, d-mean
    centre = [b[i]*h[j]+b[j]*h[i]-2*(x[i]*x[j]+y[i]*y[j]) for i, j in PAIRS]
    error = 2*(e+f)+4*(g+l+e+f)
    return [[max(0., z-error), min(1., z+error)] for z in centre]


def calibrate(rng, steps, odd=True, match=True):
    return {arm: bank(rng, *evolution(1, steps, odd, match, arm))
            for arm in ("B", "H", "real", "imag")}


def compare(rng, steps):
    singles = calibrate(rng, steps)
    prediction = forecast(singles)
    row = {}
    for label, odd in (("odd", True), ("even", False)):
        row[label] = bank(rng, *evolution(2, steps, odd))
    row["recorded"] = bank(rng, m.launch(2), dephased(steps))
    return dict(single=singles, predicted=prediction, pair=row)


def spin(rng, steps):
    """Test the returned angular four at the hub, after both charges moved."""
    v = m.w.chamber()[2]@m.tag()/sqrt(66)
    column = m.t.basis().T@v
    x, y, z, fast = r.currents()
    rate, prob = evolution(2, steps)
    result = {}
    for name, a in (("parallel", x), ("orthogonal", y), ("oblique", z), ("fast", fast)):
        b, c = x@a@column, a@x@column
        port = np.array([np.linalg.norm(b+c)**2, np.linalg.norm(b-c)**2])/4
        # A is occupied in the first three placements. No partner position cut.
        launched = int(rng.binomial(m.SHOTS, rate))
        n = int(rng.binomial(launched, prob[:3].sum()))
        bright, dark, other = map(int, rng.multinomial(n, [*port, 1-port.sum()]))
        result[name] = [m.SHOTS-launched, launched-n, other, bright, dark]
    return result


def run():
    rng = np.random.default_rng(SEED)
    paths = {i: compare(rng, i) for i in SNAPSHOTS}
    result = dict(seed=SEED, trials=m.SHOTS, paths=paths, spin=spin(rng, 4))
    for label, odd, match in (("even", False, True), ("unmatched", True, False)):
        singles = calibrate(rng, 4, odd, match)
        paths[4][label] = dict(single=singles, predicted=forecast(singles))
    return result


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
