"""Cross the single and pair sectors using a second stock with charge −3 thirds."""
from itertools import combinations, permutations
import json
from math import exp, sqrt

import numpy as np

from . import guarded_scale as route

N = 2**32
FLAGS = 2**22
ERR = 2**-14
# Clock settings fixed from a preliminary scan. They never enter the inverse.
SETTINGS = {
    1.: ((.2305, .7872, 1.0978, 2.3013),
         (.7677, 1.0782, 1.6349, 2.2817, 2.8384, 3.1490)),
    .5: ((.1550, .5926, .8472, 1.3219),
         (.4976, .7522, 1.1898, 1.2269, 1.6644, 1.9191)),
}


def cuts(w):
    return (3*int(not w[0]), 3*int(bool(w[2])), 1+3*int(bool(w[3])))


def compile_bank(stocks, gain, contact=None):
    """Apply the same physical seam comparisons before resolving any parity."""
    initial = stocks+(0,)*(4-len(stocks))
    words = sorted(set(permutations(initial)))
    field = np.array([(sum(x*x for x in cuts(w))-1)/36 for w in words])
    h = np.diag(field)
    swaps = []
    for k, (a, b) in enumerate(route.BRANCHES):
        s = np.zeros_like(h)
        for i, w in enumerate(words):
            f = list(cuts(w))
            t = route.swap_term(w[a], w[b], f[k])
            out = list(w)
            out[a], out[b], f[k] = t.left, t.right, t.flux
            if tuple(f) != cuts(out):
                raise ArithmeticError("wrong junction current")
            s[words.index(tuple(out)), i] = t.amplitude
        swaps.append(s)
        rates = np.array([contact if contact is not None and w[a] and w[b] else gain
                          for w in words])
        h += (np.eye(len(words))-s)*rates/2
    return words, words.index(initial), field, swaps, h


def select(h, start, setting):
    levels, u = np.linalg.eigh(h)
    coeff = u[start]*((1+np.exp(1j*(setting-levels)))/2)**FLAGS
    keep = float(np.linalg.norm(coeff)**2)
    if keep < .0003 or np.linalg.norm(np.delete(coeff, np.argmax(abs(coeff)))) > 1e-12*sqrt(keep):
        raise ArithmeticError("unresolved filter")
    return u@coeff/sqrt(keep), keep


def decode(counts, gain):
    """Energy difference from the opening and signed current slope per common phase."""
    if len(counts) != 6 or any(type(c) is not int or not 0 <= c <= N for c in counts):
        raise ValueError("invalid receiver counts")
    odd, kicked, electric, *scores = (x/N for x in counts)
    return 3*gain*odd+electric, 1.5*gain*(kicked-odd), gain*(sum(scores)-1.5)


def measure(stocks, gain, rng):
    words, start, field, swaps, h = compile_bank(stocks, gain)
    # A and C,D have odd index, B even. Each charge changes index by one on a hop.
    x = np.array([int(bool(w[2]))+int(bool(w[3]))-int(bool(w[0])) for w in words])
    plate = 1-2*(x % 2)
    result = []
    for setting in SETTINGS[gain][len(stocks)-1]:
        v, keep = select(h, start, setting)
        rates = [sum(np.linalg.norm(z-s@z)**2 for s in swaps)/12 for z in (v, plate*v)]
        rates.append(abs(v)**2@field)
        launch = v*(1j)**x
        for (a, b), swap in zip(route.BRANCHES, swaps, strict=True):
            after = (launch+1j*swap@launch)/sqrt(2)
            right = np.array([int(bool(w[b]))-int(bool(w[a])) for w in words])
            rates.append((1+abs(after)**2@right)/2)
        counts = rng.binomial(N, rates).tolist()
        energy, slope, current = decode(counts, gain)
        row = dict(setting=setting, counts=counts, energy=energy, slope=slope,
                   current=current, keep=keep)
        copies = 6
        if len(stocks) == 2:
            ab = v*np.array([bool(w[0] and w[1]) for w in words])
            success = float(np.linalg.norm(ab)**2)
            if success < .0003:
                raise ArithmeticError("unresolved AB selection")
            minus = np.linalg.norm(ab-swaps[0]@ab)**2/(4*success)
            # Read the load at A before the same test and keep both outcomes.
            tagged = [ab*np.array([w[0] == label for w in words]) for label in stocks]
            marked = sum(np.linalg.norm(z-swaps[0]@z)**2 for z in tagged)/(4*success)
            row['odd_ab'] = rng.binomial(N, np.clip([minus, marked], 0, 1)).tolist()
            row['missed_ab'] = int(rng.negative_binomial(2*N, success))
            copies += 2
        row['rejected'] = int(rng.negative_binomial(copies*N+row.get('missed_ab', 0), keep))
        result.append(row)
    return result


def forecast(lower, double, gain):
    """Sort by the predicted energies only. Never inspect a joint reading."""
    left = [decode(r['counts'], gain) for r in lower]
    right = [decode(r['counts'], gain) for r in double]
    return sorted((left[i][0]+right[j][0]-.25, left[i][1]+right[j][1], i, j)
                  for i, j in combinations(range(4), 2))


def run():
    route.booking()
    if (route.guarded(5), route.guarded(6)) != (3, None):
        raise ArithmeticError("load control failed")
    rng = np.random.default_rng(route.LEAD+4)
    if 2*192*exp(-2*N*ERR**2) >= .01:
        raise ArithmeticError("insufficient trials")
    return {gain: {name: measure(stocks, gain, rng) for name, stocks in
                   [('lower', (5,)), ('double', (6,)), ('joint', (5, 6))]} for gain in SETTINGS}


if __name__ == '__main__':
    print(json.dumps(run(), allow_nan=False, indent=2))
