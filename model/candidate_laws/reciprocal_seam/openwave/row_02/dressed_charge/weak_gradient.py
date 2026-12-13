"""An equal static price for three charge deposits with live three-face vacuum readout."""

from functools import cache
from itertools import pairwise
import json
from math import exp, gcd, pi, sqrt

import numpy as np
import sympy as sp

from . import passive_light as light
from . import weak_pair as m
from . import weak_supply as t

s = t.s
SEED = 79044661258065
TRIALS = 2**68
TIMES = 2**24
DONOR = 1553753016
ROUTES = ((DONOR, 1553752996, 1553752664, 1553752667, 1553752666),
          (DONOR, 1553752968, 1553752644), (DONOR, 1553752996, 1553752999))
SUPPORT = {1553752665: 6, 1553752667: 3, 1553752968: 6}
NEUTRAL = (1553752998, 1553752689)
TRIPLE = (4, 2, 10)


@cache
def graph():
    light.source()
    receipt = json.loads((light.light.HERE/"light.json").read_bytes())["aperture"]
    sites = sorted(map(int, receipt["charges"]))
    edges = sorted({tuple(sorted(e)) for w in receipt["faces"] for e in pairwise(w+[w[0]])})
    d = sp.Matrix([[int(i == a)-int(i == b) for a, b in edges] for i in sites])
    c = light.light.geometry(receipt)[1]
    g = d[:-1, :]
    return sites, edges, d, c, g.T*(g*g.T).inv()


def opening(shift):
    sites = graph()[0]
    charge = {DONOR: -6, **{p[-1]: -3 for p in ROUTES}, **SUPPORT}
    if shift:
        charge[1553752665] -= 1
        charge[1553752664] = 1
    if sum(charge.values()) or set(NEUTRAL) & charge.keys():
        raise ValueError("Check support")
    return sp.Matrix([charge.get(i, 0) for i in sites])


def write(route):
    sites, edges, d, _, _ = graph()
    kick = sp.zeros(15, 1)
    for a, b in pairwise(route):
        kick[edges.index(tuple(sorted((a, b))))] += 3 if a < b else -3
    charge = sp.zeros(13, 1)
    charge[sites.index(route[0])] = 3
    charge[sites.index(route[-1])] = -3
    if d*kick != charge:
        raise ArithmeticError("Unreturned intermediate owner")
    return kick


@cache
def field(route, shift=False):
    """Report endpoint gradients and the radiation probabilities before timing."""
    _, _, d, c, lift = graph()
    q = opening(shift)
    start = lift*q[:-1, :]
    kick = write(route)
    end = lift*(q+d*kick)[:-1, :]
    if d*start != q or d*(end-kick) != q or c.T*end != sp.zeros(3, 1):
        raise ArithmeticError("Check all cuts and final circulation")
    curl = c.T*kick
    low = sum(curl)**2/12
    high = (curl.dot(curl)-sum(curl)**2/3)/7
    extra = start+kick-end
    if extra.dot(extra) != low+high:
        raise ArithmeticError("Check both radiation bands")
    number = [float(w)/(36*om) for w, om in zip((low, high), light.light.OMEGA, strict=True)]
    return dict(initial=start.dot(start)/36, final=end.dot(end)/36, curl=tuple(map(int, curl)),
                radiation=(low+high)/36, number=number, vacuum=exp(-sum(number)))


def parity():
    """For the previous donor even arbitrary integer backgrounds cannot give equality."""
    sites, _, _, _, lift = graph()
    result = []
    for site in (1553752664, 1553752667, 1553752688, 1553752996):
        v = sp.zeros(13, 1)
        v[sites.index(1553752665)], v[sites.index(site)] = 3, -3
        k = lift*v[:-1, :]
        intercept = k.dot(k)*336/36
        slope = k.T*lift*336/18
        if not all(x.is_Integer for x in [intercept, *slope]):
            raise ValueError("Check the denominator")
        result.append((int(intercept), gcd(*map(int, slope))))
    return result


@cache
def spectrum():
    # The donor has the complementary minority label in the identical chart.
    word = np.zeros(660)
    word[m.w.WORDS.index(TRIPLE)] = 1
    p = s.measure(word)[:, 0]
    use = p > 1e-16
    x, _, _, rank = t.spectra()
    # Do not use rounded grouping keys as phases on long waits.
    y = np.add.reduceat(np.linalg.eigvalsh(m.w.chamber()[0]/2),
                        np.r_[0, np.cumsum(rank)[:-1]])/rank
    if p[~use].sum() > 1e-18 or not np.array_equal(s.lines()[0][use], x):
        raise ArithmeticError("Check angular support")
    return x, p[use], y, rank


@cache
def isolate(offset):
    """Outward integer intervals for every total price, in billionths of one unit."""
    x, _, y, _ = spectrum()

    def sums(bounds):
        lo, hi = np.array([[int(a*t.GRID), int(b*t.GRID)] for a, b in bounds],
                          dtype=np.int64).T
        return np.add.outer(lo, lo).ravel(), np.add.outer(hi, hi).ravel()

    a, b = sums(t.roots(t.THREE, x))
    c, d = sums(t.roots(t.TWO, y))
    num, den = map(int, sp.Rational(offset).as_numer_denom())
    lo = den*(a[:, None]-d)+num*t.GRID
    hi = den*(b[:, None]-c)+num*t.GRID
    gap = np.maximum(lo, -hi)
    match = gap <= 0
    if max(int(hi.max()), int(-lo.min())) >= 18.8*den*t.GRID:
        raise ArithmeticError("Check clock period")
    if match.sum() != (0 if offset else 24):
        raise ArithmeticError("Check isolated total prices")
    return match, int(gap[~match].min())/(den*t.GRID)


def launch():
    # Uniform D and unordered DD blanks. Orientation at the receiving end.
    return m.branch(2, 3)*m.branch(-2, -3)**2/(12*66)


def table(route, shift=False, times=TIMES, copied=False):
    """One joint timing test. No test of a local material or supplier price."""
    g = field(route, shift)
    x, p, y, rank = spectrum()
    charge = np.add.outer(x, x).ravel()
    neutral = np.add.outer(y, y).ravel()
    offset = g["final"]-g["initial"]
    exact, gap = isolate(offset)
    delta = charge[:, None]-neutral+float(offset)
    delta[exact] = 0.
    if copied:
        prob = np.full_like(delta, 1/times)
    elif times is None:
        prob = exact
    else:
        phase = delta/(6*pi)
        prob = (np.sinc(times*phase)/np.sinc(phase))**2
    raw = launch()*g["vacuum"]*np.outer(np.kron(p, p), np.kron(rank, rank))/66**4
    return raw*prob, charge, neutral, gap


def count(rng, probability):
    if not 0 <= probability < .001:
        raise ValueError("Check rare-event rate")
    return int(rng.binomial(2**59, probability, TRIALS//2**59).sum())


def survey(rng, energy, weights, unit, zero):
    # Frequencies of equal exact sums add. Keep even the small unmatched weights.
    n = count(rng, float(weights.sum()))
    freq, index = np.unique(energy.round(11), return_inverse=True)
    total = np.bincount(index.ravel(), weights)
    law = sum(p*s.kernel(e*s.N/(8*pi)) for e, p in zip(freq, total, strict=True))
    hist = rng.multinomial(n, law/law.sum())
    centre, bracket, floor = s.peak(hist, n)
    a, b = m.difference(bracket, zero)
    return dict(failure=TRIALS-n, n=n, centre=centre, floor=floor,
                price=[a/unit[1], b/unit[0]])


def response(energy, centre):
    # Marginal probability of landing inside the frozen pilot window.
    bins = np.arange(centre-s.WINDOW, centre+s.WINDOW+1)
    # The unnormalized sum is shift independent by Parseval. The
    # four convolved time windows have support strictly below N.
    d = (bins[None, :]-energy[:, None]*s.N/(8*pi)+s.N/2) % s.N-s.N/2
    return s.kernel(0)[0]*((np.sinc(d/4)/np.sinc(d/s.N))**8).sum(axis=1)


def run():
    rng = np.random.default_rng(SEED)

    def standard(value):
        data = rng.multinomial(2**42, s.kernel(value*s.N/(8*pi)))
        return s.peak(data, 2**42, single=True)[1]

    zero, one = standard(0.), standard(1.)
    unit = m.difference(one, zero)
    joint, charge, neutral, _ = table(ROUTES[0])
    products = survey(rng, charge, joint.sum(axis=1), unit, zero)
    supply = survey(rng, neutral, joint.sum(axis=0), unit, zero)
    ca = response(charge, products["centre"])
    cb = response(neutral, supply["centre"])
    results = []
    for route in ROUTES:
        f = field(route)
        p, _, _, gap = table(route)
        law = np.stack((ca, 1-ca))@p@np.stack((cb, 1-cb)).T
        n = count(rng, float(p.sum()))
        hits = rng.multinomial(n, law.ravel()/law.sum()).reshape(2, 2)
        flags = count(rng, launch())
        vacuum = int(rng.binomial(flags, f["vacuum"]))
        changed, _, _, small = table(route, True)
        marked = table(route, copied=True)[0]
        results.append(dict(receiver=route[-1], start=str(f["initial"]), end=str(f["final"]),
                            radiation=str(f["radiation"]), curl=f["curl"], gap=gap,
                            field=[TRIALS-flags, flags-vacuum, vacuum],
                            joint=hits.tolist(), failure=TRIALS-n, shifted_gap=small,
                            shifted=count(rng, changed.sum()), marked=count(rng, marked.sum())))
    return dict(seed=SEED, trials=TRIALS, unit=unit, parity=parity(), products=products,
                supply=supply, routes=results)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
