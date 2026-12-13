"""Neutral work supply and an independent retained record for the charged angular line."""

from fractions import Fraction
from functools import cache
import json
from math import log, pi, sqrt

import numpy as np

from . import weak_settlement as b

s, f = b.s, b.f
SEED = 79044661258062
STARTS = 2**59
TIMES = 2**21
GRID = 10**9
# Factors for twice the internal exchange on the two relevant input spaces.
COMMON = (1, -20, 90)
TWO = (COMMON, (1, 0), (1, -6), (1, -8), (1, -10), (1, -12),
       (1, -20, 88), (1, -20, 98), (1, -10, 20), (1, -30, 280, -776))
THREE = (COMMON, (1, -22, 116),
         (1, -151, 10232, -409715, 10735980, -192354265, 2386408386,
          -20242528338, 112350961267, -368431749312, 542065179060))


def launch():
    """The same A,H input as the settlement. Read it before releasing A to B."""
    rate, _ = b.launch()
    o = f.p.o
    sites, edges, *_ = o.layout()
    for x, y in ((o.X, o.Y), (o.Y, b.r.live.RETURN[0]), (o.X, o.C)):
        if tuple(sorted((sites.index(x), sites.index(y)))) not in edges:
            raise ValueError("Check neutral comparison route")
    return rate/660  # Uniform complementary H flag.


def polynomial(factors, scale=1):
    out = np.array([1], dtype=object)
    for factor in factors:
        out = np.convolve(out, np.array(factor, dtype=object))
    return [int(x)*scale**(len(out)-1-i) for i, x in enumerate(out)]


def common_degree(a, b, p=1009):
    """Modular upper bound for primitive polynomials with leading units."""
    a, b = list(a), list(b)
    if a[0] % p == 0 or b[0] % p == 0:
        raise ValueError("Lost leading coefficient")
    while b:
        while len(a) >= len(b):
            q = a[0]*pow(b[0], -1, p) % p
            for i, value in enumerate(b):
                a[i] = (a[i]-q*value) % p
            while a and not a[0]:
                a.pop(0)
        a, b = b, a
    return len(a)-1


def roots(factors, candidates):
    """Isolate all roots on disjoint rational intervals of exchange price."""
    poly = polynomial(factors)

    def evaluate(x):
        y = 0
        for c in poly:
            y = y*2*x+c
        return y

    if len(candidates) != len(poly)-1 or np.min(np.diff(candidates)) < 3/GRID:
        raise ValueError("Check complete price list")
    result = []
    for value in candidates:
        mid = round(float(value)*GRID)
        a, b0 = Fraction(mid-1, GRID), Fraction(mid+1, GRID)
        if evaluate(a)*evaluate(b0) >= 0:
            raise ValueError("Unseparated roots")
        result.append((a, b0))
    return result


@cache
def spectra():
    # Keep every charged price with overlap and every neutral level.
    weights = s.measure(s.z.three_sharp())[:, 0]
    use = weights > 1e-16
    if weights[~use].sum() > 1e-18:
        raise ArithmeticError("Unresolved overlap")
    charge = s.lines()[0][use]
    neutral, rank = np.unique(np.round(np.linalg.eigvalsh(f.w.chamber()[0]/2), 10),
                              return_counts=True)
    roots(THREE, charge)
    roots(TWO, neutral)
    return charge, weights[use], neutral, rank


@cache
def certificate(half):
    x, _, y, _ = spectra()
    left = roots(THREE, x)
    right = roots(TWO, y)
    scale = 2 if half else 1
    common = common_degree(polynomial(THREE), polynomial(TWO, scale))
    exact, other = [], []
    for i, (a, c) in enumerate(left):
        for j, (d, e) in enumerate(right):
            distance = max(a-e/scale, d/scale-c)
            if distance <= 0:
                exact.append((i, j))
            else:
                other.append(distance)
    if len(exact) != common or common != (0 if half else 2):
        raise ValueError("Check resonance count")
    return tuple(exact), min(other)


def table(half=False, times=TIMES, copied=False):
    """Joint success law for A and the untouched neutral partner Y."""
    x, prob, y, rank = spectra()
    pairs, gap = certificate(half)
    matched = np.zeros((len(x), len(y)))
    for i, j in pairs:
        matched[i, j] = 1.
    if copied:
        response = np.full_like(matched, 1/times)
    elif times is None:
        response = matched
    else:
        phase = (x[:, None]-y/(2 if half else 1))/(8*pi)
        phase[matched > 0] = 0
        response = (np.sinc(times*phase)/np.sinc(phase))**2
    # The input X is maximally mixed on the 66 pairs. Returning its
    # measured position word to the uniform sum costs a further factor 66.
    raw = launch()*np.outer(prob, rank)/66**2
    return raw*response, float(raw.sum()), float(gap)


def scan(rng, values, probability, zero, unit):
    """Read the first and strongest peaks on the same blind detector."""
    n = int(rng.binomial(STARTS, float(probability.sum())))
    output = np.zeros(s.N)
    for price, p in zip(values, probability/probability.sum(), strict=True):
        output += p*s.kernel(price*s.N/(4*pi))
    counts = rng.multinomial(n, output/output.sum())
    lower = s.peak(counts, n)[0]
    peaks = []
    for i in [lower, int(counts.argmax())]:
        # Use the original count histogram and the full denominator for both.
        if not s.WINDOW < i < s.N-s.WINDOW:
            raise ValueError("Check window")
        hits = int(counts[i-s.WINDOW:i+s.WINDOW+1].sum())
        floor = hits/n-sqrt(log(8192*s.N/.01)/(2*n))-1e-7-s.TAIL
        if floor <= 0:
            raise ValueError("Unresolved line")
        span = s.WINDOW+s.BUFFER
        a, c = s.z.p.difference((i-span, i+span), zero)
        peaks.append(dict(index=i, hits=hits, floor=floor, price=[a/unit[1], c/unit[0]]))
    return dict(failures=STARTS-n, successes=n, peaks=peaks)


def responses(values, pilot):
    """Two frozen windows and their complement, including the sidelobes."""
    i, j = [row["index"] for row in pilot["peaks"]]
    if j-i <= 2*s.WINDOW:
        raise ValueError("Check window overlap")
    out = []
    for value in values:
        p = s.kernel(value*s.N/(4*pi))
        a, c = [p[k-s.WINDOW:k+s.WINDOW+1].sum() for k in (i, j)]
        out.append([a, c, 1-a-c])
    return np.array(out)


def coincidences(rng, joint, a, record):
    """Fresh joint copies. Compare with two independent neutral openings."""
    x, _, y, rank = spectra()
    u, v = responses(x, a), responses(y, record)
    rate = joint.sum()
    independent = np.outer(joint.sum(axis=1), rank/66)
    result = {}
    for key, weights in (("together", joint), ("independent", independent)):
        prob = u.T@weights@v/rate
        n = int(rng.binomial(STARTS, rate))
        hist = rng.multinomial(n, prob.ravel()).reshape(3, 3)
        result[key] = dict(failures=STARTS-n, counts=hist.tolist())
    return result


def run():
    rng = np.random.default_rng(SEED)

    def standard(value):
        counts = rng.multinomial(2**42, s.kernel(value*s.N/(4*pi)))
        return s.peak(counts, 2**42, single=True)[1]

    zero, one = standard(0.), standard(1.)
    unit = s.z.p.difference(one, zero)
    x, _, y, _ = spectra()
    p, _, _ = table()
    a = scan(rng, x, p.sum(axis=1), zero, unit)
    record = scan(rng, y, p.sum(axis=0), zero, unit)
    controls = {}
    for name, half, times, copied in (("unit", False, TIMES, False), ("half", True, TIMES, False),
                                      ("short", True, 128, False), ("marked", False, TIMES, True)):
        weight, raw, gap = table(half, times, copied)
        count = int(rng.binomial(STARTS, weight.sum()))
        controls[name] = dict(probability=float(weight.sum()), counts=[STARTS-count, count],
                              raw=raw, min_detuning=gap)
    return dict(seed=SEED, trials=STARTS, zero=zero, one=one, receiver=a,
                reference=record, controls=controls, joint=coincidences(rng, p, a, record))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
