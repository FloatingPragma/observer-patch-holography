"""A necessary clock-gap bound for every common impulse on two weak lines."""

from fractions import Fraction as F
import json
from math import log, sin, sqrt

import numpy as np

from . import orbital_field as f

# Rows are L vacancy, U vacancy and L U. The last two columns give
# a,b for a+s sqrt(10) b on each delivered line s = -1,+1.
TABLE = ((F(2), F(15, 22), F(-23, 44)), (F(2), F(63, 22), F(-29, 220)),
         (F(-1, 2), F(-29, 66), F(-83, 660)))
BUDGET = F(3, 10000)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verify_words():
    """Exact response of all input orientations in each line and the stored pair."""
    h, p, z = f.weak.chamber()
    d = h-10*np.eye(66, dtype=int)
    require(np.array_equal(d@d@p, 10*p) and np.array_equal(p@p, 30*p), "Weak selection")
    v = (z@p).astype(np.int64)
    u = f.cur.ob.reference(10)
    stored = np.array([u[i]-u[j] for i, j in f.cur.ob.WORDS], dtype=np.int64)
    for x, y in ((stored, np.zeros_like(stored)), (v@d, v)):
        # Columns x + s sqrt(10) y. Use only terms that exchange unlike symbols.
        lower, swap = f.placements(len(x))
        upper = f.cur.WORD[:, 1] if len(x) == 132 else np.array(f.weak.WORDS)[:, 0]
        left, right = np.array(f.cur.EDGES).T
        types = (lower[:, left] != lower[:, right]).T.astype(int)+2*(upper[swap] != upper)

        def gram(xx, yy):
            return x.T@xx+10*(y.T@yy), x.T@yy+y.T@xx

        g, k = gram(x, y)
        for t, (held, a, b) in enumerate(TABLE, start=1):
            if len(x) == 132:
                a, b = held, F(0)
            mask = (types == t)[:, :, None]
            r, i = gram((x[swap]*mask).sum(axis=0), (y[swap]*mask).sum(axis=0))
            require(np.array_equal(660*r, int(660*a)*g+int(6600*b)*k) and
                    np.array_equal(660*i, int(660*a)*k+int(660*b)*g), "Exchange identity")


def coefficients(sign, visibility):
    scale = (1-1/sqrt(5))/3
    return np.array([scale*(float(a)-float(h)+sign*sqrt(10)*float(b))
                     for h, a, b in TABLE])*np.array([visibility, 1, visibility])


def curvature(row, r):
    a, b, c = row
    return a*r*r+b+c*(1-r)**2


def pulse(row, r, q):
    """Even work and odd current from the three reads, on fresh copies."""
    d1, d2 = 1-1/sqrt(5), 2/sqrt(5)
    work, speed = 0., 0.
    for a, x in zip(row, (r, 1, r-1), strict=True):
        for d in (d1, d2):
            work += a*2*sin(q*d*x/2)**2
            speed += a*d*x*sin(q*d*x)
    return np.array([work, speed])/(d1*d1+d2*d2)


def lower_current(x):
    """Rational lower polynomial for the harmonic current of one coefficient."""
    y = x*x
    return y*(2+y*(-F(".88446")+y*(F(".13037")-y*F(".00961"))))


def threshold(c, work):
    """Squared velocity at rest energy one half, given the low curvature and work."""
    return c/2*(1-1/(1+2*work)**2)


def certify(lower, ceiling, upper, high_at_zero):
    """Bound low coefficients on both sides and high coefficients from above."""
    a, b, c = upper
    vertex = c/(a+c)
    start, stop = F("-.15"), F(".35")
    require(a < 0 and c < 0 and start < vertex < stop and
            max(curvature(upper, start), curvature(upper, stop)) < 0, "Weight range")
    # At a zero of C_+, r differs from zero and only class 2 has frequency d2.
    # Hence a zero quadratic term cannot come from an identically idle pulse.
    require(high_at_zero > 0, "High-line U curvature")
    for row in (lower, ceiling):
        require(min(row) > 0 and row[2]/(row[0]+row[2]) > stop, "Low curvature")
    require(all(x <= y for x, y in zip(lower, ceiling, strict=True)), "Coefficient order")
    gaps, second, third = [], [], []
    for i in range(-3, 7):
        left, right = F(i, 20), F(i+1, 20)
        lo = curvature(lower, right)
        cap = curvature(ceiling, left)
        hi = curvature(upper, min(right, max(left, vertex)))
        # At q=2 discard the nonnegative L-vacancy current. At q=3 use
        # sin(t) <= t on that term and the separate degree-nine bounds.
        speed = lower[1]*lower_current(F(1))+lower[2]*lower_current(1-right)
        limit = (3*ceiling[0]*max(left**2, right**2)
                 + F(".86")*ceiling[1]+F(".96")*ceiling[2])
        second.append(speed**2-threshold(cap, 2*cap))
        third.append(threshold(lo, 3*lo/2)-limit**2)
        if hi <= 0:
            continue
        require(lo > hi, "Mass ordering")
        gaps.append(speed**2*(1/hi-1/lo))
    require(gaps, "No positive high line")
    require(min(second) > F(".009") and min(third) > F(".002"), "Two pulse margins")
    return min(gaps), min(second), min(third)


def envelope(visibility):
    """Outward rational bounds for the exact coefficients, with extra reader error."""
    root = F(316227766, 10**8)
    inv = F(44721359, 10**8)
    step = F(1, 10**8)
    require(root**2 < 10 < (root+step)**2 and inv**2 < F(1, 5) < (inv+step)**2,
            "Radical bounds")
    rows, ceiling = [], []
    high_at_zero = F(0)
    for sign in (-1, 1):
        row = []
        for j, (held, a, b) in enumerate(TABLE):
            corners = [(1-x)*(a-held+sign*t*b)*v/3 for x in (inv, inv+step)
                       for t in (root, root+step) for v in ((1,) if j == 1 else (visibility, 1))]
            row.append(min(corners)-BUDGET if sign == -1 else max(corners)+BUDGET)
            if sign == -1:
                ceiling.append(max(corners)+BUDGET)
            if sign == 1 and j in (1, 2):
                high_at_zero += min(corners)-BUDGET
        rows.append(row)
    return certify(rows[0], ceiling, rows[1], high_at_zero)


def rates(sign, visibility):
    """Three separate sign tests. The third bin includes all other contents."""
    u = f.cur.ob.reference(10)[:, 0]/2
    success = .5
    if sign:
        pair = f.weak.select(f.weak.source(10, u))[2][int(sign > 0)]
        success *= float(pair @ pair)
        state = f.weak.chamber()[2]@pair
        upper = np.array(f.weak.WORDS)[:, 0]
    else:
        state = np.array([u[i]-u[j] for i, j in f.cur.ob.WORDS])
        upper = f.cur.WORD[:, 1]
    state /= np.linalg.norm(state)
    lower, swap = f.placements(len(state))
    left, right = np.array(f.cur.EDGES).T
    types = (lower[:, left] != lower[:, right]).T.astype(int)+2*(upper[swap] != upper)
    result = []
    for t in (1, 2, 3):
        mask = types == t
        p = np.sum(mask*state**2)/30
        delta = np.sum(mask*state*state[swap])/30*(1 if t == 2 else visibility)
        require(abs(delta) <= p <= 1, "Content rates")
        result.append([(p+delta)/2, (p-delta)/2, 1-p])
    return success, np.array(result)


def detector(rng, visibility):
    n = 2**38
    # Conditional samples. Charge herald, gateway and line failures precede the meter.
    attempts = []
    readings = []
    for sign in (0, -1, 1):
        success, banks = rates(sign, visibility)
        for p in banks:
            misses = int(rng.negative_binomial(n, success))
            plus, minus, other = map(int, rng.multinomial(n, p))
            attempts.append([misses, plus, minus, other])
            readings.append((plus-minus)/n)
    data = np.reshape(readings, (3, 3))
    added = 10*(1-1/sqrt(5))*(data[1:]-data[0])
    error = 20*(1-1/sqrt(5))*sqrt(2*log(36/.01)/n)+1e-10
    lo, hi = added
    bound, m2, m3 = certify([F(x-error) for x in lo], [F(x+error) for x in lo],
                            [F(x+error) for x in hi], F(hi[1]-error)+F(hi[2]-error))
    return dict(visibility=visibility, banks=attempts, coefficients=added.tolist(),
                error=error, necessary_gap=float(bound), pulse_margins=[float(m2), float(m3)])


def run():
    verify_words()
    internal, electric = envelope(F(1)), envelope(F(".94"))
    require(internal[0] > F("4.79") and electric[0] > F("4.09"), "Check speed separation")
    seed = 79044661258012
    rng = np.random.default_rng(seed)
    overlap = f.overlap()
    require(np.all((.9478 < overlap) & (overlap < .94781)), "Check field calibration")
    counters = [detector(rng, r) for r in (1, float(overlap.mean()))]
    require(all(b["necessary_gap"] > 4 for b in counters), "Counter test")
    return dict(seed=seed, internal_bound=float(internal[0]), high_visibility_bound=float(electric[0]),
                high_visibility_margins=[float(x) for x in electric[1:]],
                counters=counters)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
