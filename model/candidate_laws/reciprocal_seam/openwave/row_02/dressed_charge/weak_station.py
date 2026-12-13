"""Neutral work on a live four-chamber reference. Keep every angular price and supplier exit."""

from functools import cache
import json
from math import log, pi, sqrt

import numpy as np

from . import weak_active as a
from . import weak_supply as t

s, m = t.s, a.m
SEED = 79044661258063
TIMES = 2**25
TRIALS = 2**59
STEP = 1/5
LAP = np.array([[3, -1, -1, -1], [-1, 1, 0, 0], [-1, 0, 1, 0], [-1, 0, 0, 1]])
SETTINGS = {
    "ordinary": (1, True, False), "half": (.5, True, False), "double": (2, True, False),
    "even": (1, False, False), "triple": (1, True, True),
}


@cache
def delivery():
    """Input test at B, followed by one strict service and the entire angular survey."""
    v = m.w.source(0, m.p.reference(0))
    prob = s.measure(v)[:, 0]
    use = prob > 1e-16
    if use.sum() != 3 or prob[~use].sum() > 1e-18:
        raise ArithmeticError("Check the full weak angular support")
    return s.lines()[0][use], prob[use]*m.p.branch(-2, -3)/(24*4*12**2)


@cache
def neutral():
    """X starts mixed. Resolve its unordered pair. Keep every word and final frequency."""
    e, u = np.linalg.eigh(m.w.chamber()[0]/2)
    start = np.r_[0, np.flatnonzero(np.diff(e) > 1e-12)+1]
    diagonal = np.add.reduceat(u**2, start, axis=1)
    return e[start], diagonal.T@diagonal/66


def position(setting):
    gain, odd, triple = SETTINGS[setting]
    prices = np.array([m.price(1, (i,))-m.price(0, ()) for i in range(4)])
    if triple:
        prices[2] -= .5
    return np.diag(prices)+(-1 if odd else 1)*gain*LAP/2


def factors(matrix):
    """Characteristic polynomial of the integer arrowhead 4T in the variable 4 eta."""
    h = np.rint(4*matrix).astype(int)
    if not np.array_equal(h, 4*matrix) or np.any(np.triu(h[1:, 1:], 1)):
        raise ValueError("Check arrowhead")
    linear = [(1, -int(x)) for x in h.diagonal()]
    out = t.polynomial(linear)
    for i in range(1, 4):
        minor = t.polynomial(linear[1:i]+linear[i+1:])
        for j, c in enumerate(minor):
            out[j+2] -= int(h[0, i])**2*c
    return [out]


@cache
def isolate(setting):
    """All 3 x 4 x 16 x 16 comparisons, using sign changes at rational endpoints."""
    y = t.roots(t.TWO, neutral()[0])
    # The middle charged price is r+3 by the integer column test.
    k = t.roots((t.COMMON,), delivery()[0][::2])
    r = y[1]
    matrix = position(setting)
    # roots() isolates half the polynomial roots.
    eta = [(lo/2, hi/2) for lo, hi in t.roots((tuple(factors(matrix)[0]),),
                                             2*np.linalg.eigvalsh(matrix))]
    prices = [(k[0][0]-r[1], k[0][1]-r[0]), (3, 3), (k[1][0]-r[1], k[1][1]-r[0])]
    matches, gap = [], 100
    for i, (x0, x1) in enumerate(prices):
        for j, (a0, a1) in enumerate(eta):
            for l, (b0, b1) in enumerate(y):
                for h, (c0, c1) in enumerate(y):
                    lo, hi = x0+a0-b1+c0, x1+a1-b0+c1
                    if not -15 < lo <= hi < 15:
                        raise ArithmeticError("Check timing period")
                    if lo <= 0 <= hi:
                        matches.append((i, j, l, h))
                    else:
                        gap = min(gap, max(lo, -hi))
    expected = [(0, 2, 5, 1), (1, 2, 3, 0), (1, 2, 12, 3), (2, 2, 13, 1)]
    if matches != (expected if setting == "ordinary" else []):
        raise ArithmeticError("Unresolved coincidences")
    return tuple(matches), gap


def response(setting="ordinary", times=TIMES, copied=False, parity=False):
    """Probabilities indexed by charged price, X before, X after, and receiving owner."""
    x, px = delivery()
    y, py = neutral()
    eta, u = np.linalg.eigh(position(setting))
    exact = np.zeros((3, 4, 16, 16), bool)
    for index in isolate(setting)[0]:
        exact[index] = True
    # j of M-1 increments after insertion. A common X phase drops out.
    delta = (x[:, None, None, None]-a.prices()[0]+eta[None, :, None, None]
             -y[None, None, :, None]+y)
    delta[exact] = 0.
    columns = u*u[1]
    if parity:
        if not SETTINGS[setting][1]:
            raise ValueError("This parity reader assumes the alternating background")
        # S_BZ is minus the site permutation. Its positive output is the difference.
        columns = (columns[[1]]-columns[[3]])/sqrt(2)
    if times is None:
        p = np.einsum("alhr,sl->ahrs", exact, columns)**2
    elif copied:
        # Keep the timing outcome. Sum probabilities, including interference
        # of different positional energies within each timing branch.
        gram = amplitude(eta[:, None]-eta, times).real
        p = np.diag(columns@gram@columns.T)/times
    else:
        p = abs(np.einsum("alhr,sl->ahrs", amplitude(delta, times), columns))**2
    return px[:, None, None, None]*py[None, :, :, None]*p


def amplitude(delta, times):
    if times < 1:
        raise ValueError("Need a timing choice")
    d = delta*(STEP/(2*pi))
    return np.exp(-1j*pi*(times-1)*d)*np.sinc(times*d)/np.sinc(d)


def window(value):
    return s.kernel(value*s.N/(4*pi))


def pilot(rng, probability):
    counts = rng.multinomial(TRIALS, [probability.sum(), 1-probability.sum()])
    weights = probability.sum(axis=(1, 2, 3))
    hist = sum(w*window(x) for w, x in zip(weights, delivery()[0], strict=True))
    data = rng.multinomial(int(counts[0]), hist/hist.sum())
    return read(data)


def read(data):
    """Largest peak on a nonnegative one-period clock. Report the full denominator."""
    n = int(data.sum())
    i = int(data.argmax())
    mass = int(data[(i+np.arange(-s.WINDOW, s.WINDOW+1)) % s.N].sum())
    radius = sqrt(log(8192*s.N/.01)/(2*n))+1e-7
    if mass/n <= radius+s.TAIL:
        raise ArithmeticError("No line")
    return dict(trials=n, peak=i, hits=mass, floor=mass/n-radius-s.TAIL)


def inside(value, centre):
    return window(value)[(centre+np.arange(-s.WINDOW, s.WINDOW+1)) % s.N].sum()


def unit_bracket(rng):
    def standard(value):
        data = rng.multinomial(2**42, window(value))
        return s.peak(data, 2**42, single=True)[1]

    zero, one = standard(0.), standard(1.)
    return zero, m.p.difference(one, zero)


def compare(rng, p, receiver, before, after):
    """Three independent clock windows on the same copy followed by all four cut readings."""
    def weight(values, centre):
        z = np.array([inside(x, centre) for x in values])
        return np.stack((z, 1-z))
    x, y = delivery()[0], neutral()[0]
    law = np.einsum("xyzh,ix,jy,kz->ijkh", p, weight(x, receiver), weight(y, before),
                    weight(y, after))
    n = int(rng.binomial(TRIALS, law.sum()))
    table = rng.multinomial(n, law.ravel()/law.sum()).reshape(law.shape)
    return dict(failures=TRIALS-n, counts=table.tolist())


def interference(rng, p):
    """Read B-Z transposition parity, or first copy the occupied position."""
    dephased = p[:, :, :, [1, 3]].sum()/2
    signed = response(parity=True).sum()
    result = {}
    for key, rate in (("live", signed), ("copied", dephased)):
        n = int(rng.binomial(TRIALS, p.sum()))
        count = int(rng.binomial(n, rate/p.sum()))
        result[key] = [TRIALS-n, n-count, count]
    return result


def run():
    rng = np.random.default_rng(SEED)
    zero, unit = unit_bracket(rng)
    p = response()
    receiver = pilot(rng, p)
    x, y = delivery()[0], neutral()[0]
    hit = np.array([inside(value, receiver["peak"]) for value in x])
    supply = np.einsum("ijkl,i->jk", p, hit)
    n = int(rng.binomial(TRIALS, supply.sum()))

    def scan(weights):
        hist = sum(w*window(v) for w, v in zip(weights, y, strict=True))
        return read(rng.multinomial(n, hist/hist.sum()))

    # Independent copies for the two X histograms with the receiver cut.
    before = scan(supply.sum(axis=1))
    n = int(rng.binomial(TRIALS, supply.sum()))
    after = scan(supply.sum(axis=0))
    for row in (receiver, before, after):
        size = s.WINDOW+s.BUFFER
        lo, hi = m.p.difference((row["peak"]-size, row["peak"]+size), zero)
        if not 0 < lo < hi < s.N:
            raise ValueError("Check clock wrap")
        row["energy"] = [lo/unit[1], hi/unit[0]]
    paired = compare(rng, p, receiver["peak"], before["peak"], after["peak"])
    controls = {}
    for key in (*SETTINGS, "copied", "brief"):
        setting = key if key in SETTINGS else "ordinary"
        rate = float(response(setting, 32 if key == "brief" else TIMES, key == "copied").sum())
        controls[key] = dict(expected=rate*TRIALS, successes=int(rng.binomial(TRIALS, rate)),
                             detuning=float(isolate(setting)[1]))
    return dict(seed=SEED, trials=TRIALS, zero=zero, unit=unit, receiver=receiver, before=before,
                after=after, loss=m.p.difference(before["energy"], after["energy"]),
                joint=paired, controls=controls, parity=interference(rng, p))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
