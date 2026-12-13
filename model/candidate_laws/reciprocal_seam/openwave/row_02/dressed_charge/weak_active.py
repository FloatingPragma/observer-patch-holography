"""Measure stationary thresholds with chamber mobility, donor work and live field prices."""

from functools import cache
import json
from math import asin, log, pi, sin, sqrt

import numpy as np

from . import weak_wedge as w

m, s = w.m, w.r.survey
SEED = 79044661258061
N = 2**19
WIDTH = 216
RANGE = s.BUFFER+s.WINDOW


@cache
def prices():
    """Use all thirty exchange comparisons on the actual local columns."""
    u = m.p.blank(m.p.reference(0))
    c = m.tag()
    return float(u@m.w.ob.chamber()[0]@u/2), float(c@m.w.chamber()[0]@c/2)


def matrix(n, gain, odd, match=False):
    """Continuous sum observable, with no change of inventory inside the meter."""
    if not 0 <= gain <= 2 or (n == 2 and match):
        raise ValueError("Check gain and link duty")
    if n:
        v = w.insert(n, odd)
        indices = [w.swap(n, 0, i) for i in w.EDGES]
        field = w.field(n, match)
    else:
        v = m.reference(odd)
        indices = []
        for i in w.EDGES:
            perm = np.arange(4)
            perm[0], perm[i] = i, 0
            indices.append([m.ORDER.index(tuple(np.array(x)[perm])) for x in m.ORDER])
        f = m.electric(0, ())
        field = np.full(len(v), m.price(0, ())+2*match*f[m.o.H, m.o.A]**2/36)
    identity = np.eye(len(v))
    r, k = prices()
    internal = (4-n)*r+n*k
    h = np.diag(field+internal)+gain*sum(identity-identity[idx] for idx in indices)/2
    return h, v


def spectrum(n, gain, odd, match=False):
    h, v = matrix(n, gain, odd, match)
    e, a = np.linalg.eigh(h)
    rate = float(np.vdot(v, v).real)
    weights = abs(a.T@v)**2/rate
    # Lines within the numerical degeneracy tolerance have one meter law.
    start = np.r_[0, np.flatnonzero(np.diff(e) > 1e-12)+1]
    if np.max(np.maximum.reduceat(e, start)-e[start]) > 1e-11:
        raise ArithmeticError("Unresolved cluster")
    p = np.add.reduceat(weights, start)
    use = p > 1e-19
    if p[~use].sum() > 1e-17:
        raise ArithmeticError("Unresolved spectral mass")
    return rate, e[start[use]], p[use]


def record(rng, rate, energies, weights):
    """Fold the two signs of the reflection angle into one measured histogram."""
    if abs(sum(weights)-1) > 1.e-11:
        raise ArithmeticError("Missing sector")
    prob = np.zeros(N)
    for e, p in zip(energies, weights, strict=True):
        centre = asin(sqrt(e/WIDTH))*N/pi
        prob += p*s.kernel(centre, N)
    folded = prob[:N//2+1].copy()
    folded[1:-1] += prob[:N//2:-1]
    n = int(rng.binomial(m.SHOTS, rate))
    return rng.multinomial(n, folded/folded.sum())


def read(counts):
    """Return all strong isolated windows, without access to eigenvalues."""
    n = int(counts.sum())
    if not n or len(counts) != N//2+1:
        raise ValueError("Incomplete histogram")
    error = sqrt(log(8192*N/.01)/(2*n))+1.e-8
    strong = np.flatnonzero(counts > 2*n*error)
    out = []
    for i in strong[np.argsort(-counts[strong])]:
        if any(abs(i-line["index"]) <= 2*RANGE for line in out):
            continue
        if not RANGE < i < N//2-RANGE:
            raise ValueError("Check folded boundary")
        hits = int(counts[i-s.WINDOW:i+s.WINDOW+1].sum())
        floor = hits/n-error-2*s.TAIL
        if floor > 0:
            interval = [sin(pi*(i+x)/N)**2 for x in (-RANGE, RANGE)]
            out.append(dict(index=int(i), hits=hits, floor=floor, fraction=interval))
    if not out:
        raise ValueError("No line resolved")
    return dict(failures=m.SHOTS-n, n=n, lines=sorted(out, key=lambda x: x["index"]))


def subtract(row, blank, unit):
    if len(blank["lines"]) != 1 or len(unit["lines"]) != 1:
        raise ValueError("Check reference")
    zero, scale = [item["lines"][0]["fraction"] for item in (blank, unit)]
    if scale[0] <= 0:
        raise ValueError("Check unit")
    def bracket(line):
        delta = m.p.difference(line["fraction"], zero)
        ends = [z/u for z in delta for u in scale]
        return [min(ends), max(ends)]
    return [bracket(x) for x in row["lines"]]


def acquire(rng, unit, gain, odd=True):
    def measure(n, match=False):
        return read(record(rng, *spectrum(n, gain, odd, match)))

    blank = measure(0)
    one = measure(1)
    data = dict(gain=gain, blank=blank, one=one, single=subtract(one, blank, unit))
    if odd:
        reference, calibration, pair = measure(0, True), measure(1, True), measure(2)
        matched = subtract(calibration, reference, unit)
        if len(matched) != 4:
            raise ValueError("Missing one-charge input")
        predicted = [[x+y for x, y in zip(matched[1], matched[j], strict=True)]
                     for j in (0, 2, 3)]
        data.update(reference=reference, calibration=calibration, pair=pair,
                    matched=matched, predicted=predicted, joint=subtract(pair, blank, unit))
    return data


def run():
    rng = np.random.default_rng(SEED)
    unit = read(record(rng, 1., [1.], [1.]))
    return dict(seed=SEED, trials=m.SHOTS, unit=unit,
                odd=[acquire(rng, unit, g) for g in (.5, 1., 2.)],
                even=acquire(rng, unit, 1., False))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
