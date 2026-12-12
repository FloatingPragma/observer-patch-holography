"""Measure single-seam impulse response after a neutral supplier registers the work."""

from functools import cache
from itertools import permutations
import json
from math import log, sqrt

import numpy as np

from . import weak_station as f

m = f.m
SEED = 79044661258064
TRIALS = 2**81
BLOCK = 2**61
# Measured X bins in increasing order of supplier loss. The second and
# third branches give the same bill with different neutral occupations.
BILLS = ((71320, 28829), (62582, 0), (125165, 62582), (137288, 28829))
MOUTHS = ((4, 4), (4, 8), (0, 0), (8, 10))
NEGATIVE = np.array([0, 0, 1, 1])


@cache
def tags():
    """The three orthogonal columns populated by insertion, in price order."""
    h, odd, quartet = f.s.chamber()
    q = odd@m.w.source(0, m.p.reference(0))
    q -= quartet@q
    energy, weights = f.delivery()
    columns = []
    for i, x in enumerate(energy):
        v = q.copy()
        for j, y in enumerate(energy):
            if i != j:
                v = (h@v-y*v)/(x-y)
        columns.append(v/sqrt(weights[i]*27648))
    return np.array(columns)


@cache
def words():
    """Blank v, blank z, double, then all three charged columns."""
    u, r, axis = m.slow()
    v = (u-r)/sqrt(2)
    entries, rows = [], []
    for i in range(12):
        entries.append(tuple(3*int(p == i) for p in range(12)))
        rows.append([0., 0., axis[i], 0., 0., 0.])
        for j in range(12):
            if i == j:
                continue
            entries.append(tuple(int(p == i)+2*int(p == j) for p in range(12)))
            rows.append([(v[j]-v[i])/sqrt(24), (axis[j]-axis[i])/sqrt(24), 0., 0., 0., 0.])
    for (i, j, k), row in zip(m.w.WORDS, tags().T, strict=True):
        entries.append(tuple(int(p == i)+2*int(p in (j, k)) for p in range(12)))
        rows.append([0., 0., 0., *row])
    return np.array(entries), np.array(rows)


@cache
def slot(i):
    """Compress all sixteen one-slot matrix units. Other eleven labels must match."""
    positions, records = words()
    unseen = np.delete(positions, i, axis=1)
    _, index = np.unique(unseen, axis=0, return_inverse=True)
    t = np.zeros((int(index.max())+1, 4, 6))
    t[index.ravel(), positions[:, i]] = records
    return np.einsum("wai,wbj->abij", t, t)


@cache
def frame():
    """Isometry into A,B against the unmeasured spectator pair H,Z."""
    t = np.zeros((36, 36, 12))
    for k in range(3):
        for order in permutations(range(4)):
            p = order.index(3)
            a, b, h, z = [k+3 if i == 3 else i for i in order]
            t[6*a+b, 6*h+z, 4*k+p] = m.sign(order)/sqrt(6)
    return t


@cache
def operators(i, j):
    """Three effects on the incident space, keeping *all* outputs of the swap."""
    a, b = slot(i), slot(j)

    def lift(op):
        return np.einsum("hpa,hk,kpb->ab", frame(), op.reshape(36, 36), frame(),
                         optimize=True)

    swap = lift(np.einsum("abik,bajl->ijkl", a, b))
    front = sum(NEGATIVE[k]*a[k, k] for k in range(4))
    back = sum(NEGATIVE[k]*b[k, k] for k in range(4))
    delta = lift(np.kron(front, np.eye(6))-np.kron(np.eye(6), back))
    n = np.diag(np.tile([0., 1., 0., 0.], 3))
    identity = np.eye(12)
    work = (identity-swap)/2
    # Bit probability (excess negatives + 1)/3, including -1 and 2.
    common = (identity+n+delta/2)/3
    difference = .5j*(n@swap-swap@n)/3
    return work, common+difference, common-difference


@cache
def amplitudes():
    """All charged and position amplitudes before the terminal detectors."""
    x, px = f.delivery()
    y, _ = f.neutral()
    eta, u = np.linalg.eigh(f.position("ordinary"))
    delta = (x[:, None, None, None]-f.a.prices()[0]+eta[None, :, None, None]
             -y[None, None, :, None]+y)
    for index in f.isolate("ordinary")[0]:
        delta[index] = 0.
    z = np.einsum("akhi,bk,a->hiab", f.amplitude(delta, f.TIMES), u*u[1], np.sqrt(px))
    return z.reshape(16, 16, 12)


@cache
def prepared(bill):
    """Condition only on the two X clock windows. No receiver frequency cut."""
    y, py = f.neutral()
    v = amplitudes()
    for k, centre in enumerate(bill):
        p = np.array([f.inside(e, centre) for e in y])
        py = py*(p[:, None] if k == 0 else p)
    rho = np.einsum("ijk,ijl,ij->kl", v, v.conj(), py)
    rate = float(rho.trace().real)
    return rate, rho/rate


def probabilities(rho, pair, phase, half=False):
    """Impulse of the supplied phase per additional negative at B."""
    d = np.tile([1, phase, 1, 1], 3)
    after = d[:, None]*rho*d.conj()
    work, plus, minus = [np.trace(after@effect).real for effect in operators(*pair)]
    if not half:
        return np.array([work, plus, minus])
    # The same two exposure settings at half contact gain. In the altered
    # law the parity projector has half the original work price.
    before = (1+after.diagonal()[1::4].sum().real)/3
    common = before+(1-1/sqrt(2))*((plus+minus)/2-before)
    odd = (plus-minus)/(2*sqrt(2))
    return np.array([work, common+odd, common-odd])


def count(rng, rate, p):
    # Freeze negligible last-bit differences before the aggregate sampler.
    # The acceptance rounding is relative. The binary rounding is absolute.
    n = int(rng.binomial(BLOCK, float(f"{rate:.10e}"), TRIALS//BLOCK).sum())
    k = int(rng.binomial(n, round(float(p), 12)))
    return [TRIALS-n, n-k, k]


def measured(row):
    miss, other, hits = row
    if sum(row) != TRIALS or min(row) < 0 or miss == TRIALS:
        raise ValueError("Check count")
    return hits/(other+hits), sqrt(log(8192/.01)/(2*(other+hits)))+1e-10


def decode(rows):
    """Two signed responses. One uses only odd parity and one only the cut bit."""
    def contrast(weights):
        centre, radius = 0., 0.
        for weight, row in zip(weights, rows, strict=True):
            z, e = measured(row)
            centre += weight*z
            radius += abs(weight)*e
        return [centre-radius, centre+radius]

    return dict(work=contrast([.5, -.5, 0, 0, 0, 0]),
                current=contrast([0, 0, -.75, .75, .75, -.75]))


def acquire(rng, bill, pair, copied=False, half=False):
    rate, rho = prepared(bill)
    if copied:
        rho = rho*np.tile(np.eye(4), (3, 3))
    p = [probabilities(rho, pair, v, half) for v in (1, -1, 1j, -1j)]
    rows = [count(rng, rate, x) for x in [p[0][0], p[1][0], *p[2][1:], *p[3][1:]]]
    return dict(ports=pair, copied=copied, half=half, counts=rows, **decode(rows))


def geometry():
    """A price-independent angular prediction using only proper port rotations."""
    _, chart, _ = m.w.ob.marker.geometry()
    antipode = m.w.ob.chamber()[2]
    u, r, axis = m.slow()
    slow = np.array([m.p.reference(0), (u-r)/sqrt(2), axis])
    q = np.zeros((36, 36))
    for p in chart[::2]:
        turn = np.eye(12)[p]
        q += m.w.ob.character(p)*np.kron((turn+turn[antipode])/2, slow@turn@slow.T)/15
    columns = 6*q[:, 0].reshape(12, 3)[:, 1:]
    return q, columns@columns.T/3


def ratio(lines):
    """Bound the ratio of successive increments, including the shared middle interval."""
    (a, b), (c, d), (e, g) = lines
    if not b < c <= d < e:
        raise ValueError("Unresolved order")
    return [(c-b)/(g-c), (d-a)/(e-d)]


def compare(rows, reader):
    # The 4-8 comparison has positive curvature at zero impulse. Use both
    # middle bills separately, never combining their counts.
    inverse = []
    for row in rows:
        a, b = row["readings"][1][reader]
        if b >= 0:
            raise ValueError("No positive curvature")
        inverse.append([-1/a, -1/b])
    return dict(inverse=inverse, ratios=[ratio([inverse[0], row, inverse[-1]])
                                        for row in inverse[1:3]])


def run():
    rng = np.random.default_rng(SEED)
    data = []
    for bill in BILLS:
        scans = [acquire(rng, bill, pair) for pair in MOUTHS]
        scans.append(acquire(rng, bill, MOUTHS[0], True))
        data.append(dict(centres=bill, readings=scans))
    changed = acquire(rng, BILLS[0], MOUTHS[1], half=True)
    _, (lo, hi) = f.unit_bracket(rng)
    span = 2*(f.s.WINDOW+f.s.BUFFER)
    prices = [[(i-j-span)/hi, (i-j+span)/lo] for i, j in BILLS]
    return dict(seed=SEED, trials=TRIALS, bills=data, work=compare(data, "work"),
                current=compare(data, "current"), half=changed, loss=prices,
                ratios=[ratio([prices[0], mid, prices[-1]]) for mid in prices[1:3]])


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
