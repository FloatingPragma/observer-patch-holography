"""Compare moving one excess charge with recovering its entire angular line."""

from collections import defaultdict
from functools import cache
from itertools import product
import json
from math import comb, exp, log, pi, sqrt

import numpy as np
import sympy as sp

from ....electric import swap_term
from . import weak_split as t

g = t.g
T = g.ROUTES[1][-1]
PATHS = ((t.R, t.Z, 1553752664, 1553752688, T),
         (t.R, t.Z, t.J, 1553752968, T))
SEED = 79044661258067
STARTS = 2**59


@cache
def route(path):
    """The two alternative routes between the stationary deposits."""
    if path not in PATHS:
        raise ValueError("Check both end owners")
    _, _, d, c, lift = g.graph()
    q = g.opening(False)+d*g.write(t.ROUTE)
    kick = g.write(path)
    if q+d*kick != g.opening(False)+d*g.write(g.ROUTES[1]):
        raise ArithmeticError("Different final charge")
    before, after = (lift*v[:-1, :] for v in (q, q+d*kick))
    if before.dot(before) != after.dot(after) or before.dot(before) != sp.Rational(297, 4):
        raise ArithmeticError("Unequal static prices")
    curl = c.T*kick
    low = sum(curl)**2/12
    high = (curl.dot(curl)-sum(curl)**2/3)/7
    if (before+kick-after).dot(before+kick-after) != low+high:
        raise ArithmeticError("Missing circulation")
    occupation = sum(float(x)/(36*w) for x, w in zip(
        (low, high), g.light.light.OMEGA, strict=True))
    return dict(curl=list(map(int, curl)), radiation=str((low+high)/36),
                overlap=exp(-occupation/2))


def subset(k, angular):
    """Amplitude for the original column at T and its uniform blank back at R."""
    if angular:
        # Average over all k-sets. Include all three singles and the T double.
        return sp.Rational(k*comb(k, 3), 12*comb(12, 3))
    # L crosses. Both doubles cross or both stay.
    return sp.Rational(k*(k*(k-1)+(12-k)**2), 12*132)


@cache
def lines(angular):
    """Expand the simultaneous release in its total odd counts."""
    z = sp.Symbol("z")
    p = (1-z)/2
    poly = sp.Poly(sum(comb(12, k)*subset(k, angular)*p**k*(1-p)**(12-k)
                       for k in range(13)), z)
    counts = [(-1)**i*poly.nth(i) for i in range(poly.degree()+1)]
    if min(counts) <= 0 or sum(counts) != 1:
        raise ArithmeticError("Incomplete odd-count law")
    return tuple(counts)


def local_outputs(angular, angle):
    """Read T before any return filter. Sum histories with identical terminal labels."""
    stay = (1+np.exp(-1j*angle))/2
    move = 1-stay
    # In the angular sector unordered slot pairs identify the input word.
    # In the loaded sector they fix L but can leave two D assignments coherent.
    starts = [(4, 5, 5)] if angular else [(5,)+(0,)*i+(6,) for i in range(11)]
    out = defaultdict(complex)
    for left, j in product(starts, range(12)):
        touched = sorted({i for i, x in enumerate(left) if x} | {j})
        for mask in product((False, True), repeat=len(touched)):
            score = 1.
            result = []
            flux = 0
            for i, hit in zip(touched, mask, strict=True):
                x = left[i] if i < len(left) else 0
                y = 6 if j == i else 0
                if hit:
                    term = swap_term(x, y)
                    flux += term.flux
                    x, y = term.left, term.right
                score *= move if hit else stay
                result.append((i, x, y))
            out[tuple(result), flux] += score
    # Every history with these labels has the same displacement on the path.
    dist = np.zeros(4)
    for (record, flux), amplitude in out.items():
        n = sum(b in (5, 6) for _, _, b in record)
        if flux != 3*(n-1):
            raise ArithmeticError("Charge and field disagree")
        dist[n] += abs(amplitude)**2/(12*len(starts))
    if abs(dist.sum()-1) > 1e-12:
        raise ArithmeticError("Missing exits")
    return dist


@cache
def source(angular):
    if not angular:
        return t.loading(), 1
    return float(t.comparison(t.R, True)[0][0].sum()), 2**14


def forecast(bank, angle):
    """Use only the total odd counts on the path-marked copies."""
    hits = np.array(bank["counts"])
    n = np.arange(len(hits))
    amp = (hits/sum(hits))@((-1)**n*np.exp(-1j*n*angle))
    # Each quadrature has range at most two.
    radius = 2*sqrt(2)*bank["radius"]
    return [max(0., abs(amp)-radius)**2, min(1., abs(amp)+radius)**2]


def reading(rng, angular, path):
    f = route(path)
    eta = f["overlap"]
    # The reader admits every total count, including unpopulated lines.
    n = np.arange(13)
    w = np.zeros(13)
    w[:len(lines(angular))] = lines(angular)
    # Accumulate all rejections. Fresh terminal measurements for each setting.
    def draw(law, accept=1.):
        rate, blocks = source(angular)
        m = int(rng.binomial(STARTS, rate*accept, blocks).sum())
        if m == 0 or min(law) < -1e-13 or abs(sum(law)-1) > 1e-12:
            raise ArithmeticError("Check acceptance and all probabilities")
        hits = rng.multinomial(m, np.clip(law, 0., 1.)/sum(law))
        return dict(failure=blocks*STARTS-m, counts=hits.tolist(),
                    radius=sqrt(log(8192/.01)/(2*m))+1e-9)

    def signal(law, values):
        row = draw(law)
        y = values@np.array(row["counts"])/sum(row["counts"])
        d = np.ptp(values)*row["radius"]
        return row, [float(y-d), float(y+d)]

    # The controlled full transfer has relative amplitudes eta:1. Select the
    # final vacuum and one control sign, or retain an extra path copy.
    accept = eta**2/(1+eta**2)
    banks = [draw(w*(1+b*eta*(-1)**n), accept) for b in (1, -1, 0)]
    samples = []
    for angle in (pi/3, pi/2, pi):
        prob = local_outputs(angular, angle)
        charge, mean = signal(prob, np.arange(-1, 3))
        p = (1-np.exp(-1j*angle))/2
        # Direct transfer with no intermediate record. Independent of the
        # Fourier prediction extracted from recorded odd counts.
        amp = p**3*(1+3*p)/4 if angular else p*(11-19*p+20*p**2)/12
        recovered = abs(amp)**2
        # The same displacement applies to every successful word.
        flags = draw([1-recovered, recovered*(1-eta**2), recovered*eta**2])
        y = sum(flags["counts"][1:])/sum(flags["counts"])
        samples.append(dict(charge=charge, excess=mean, recovery=flags,
                            tag=[max(0., y-flags["radius"]), min(1., y+flags["radius"])],
                            predicted=forecast(banks[2], angle)))
    contrast = []
    for power in (1, 2, 3):
        value = n**power
        v, err = 0., 0.
        for sign, bank in zip((1, -1), banks[:2], strict=True):
            v += sign*(value@np.array(bank["counts"], float))/sum(bank["counts"])/2
            err += float(np.ptp(value))*bank["radius"]/2
        contrast.append([v-err, v+err])
    return dict(samples=samples, odd=banks, difference=contrast)


def run():
    rng = np.random.default_rng(SEED)
    return dict(seed=SEED, lines={name:list(map(str, lines(a))) for a, name in
                                 [(True, "angular"), (False, "loaded")]},
                routes=[dict(path=list(path), field=route(path),
                             loaded=reading(rng, False, path),
                             angular=reading(rng, True, path)) for path in PATHS])


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
