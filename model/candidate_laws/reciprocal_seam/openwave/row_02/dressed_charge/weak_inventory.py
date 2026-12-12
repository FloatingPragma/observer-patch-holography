"""Find the lowest two-rail signal in the signed colour-singlet chamber."""

from fractions import Fraction
from functools import cache
from itertools import combinations
import json
from math import log, sqrt

import numpy as np
from scipy import sparse

from . import weak_rail as rail

c = rail.c
SEED = 79044661258233
WORDS = np.array([(*w, d) for w in c.WORDS for d in range(12) if d not in w])
KEY = 12**np.arange(5)
INDEX = np.full(12**5, -1)
INDEX[WORDS@KEY] = np.arange(len(WORDS))
SWAP = INDEX[WORDS[:, [0, 1, 2, 4, 3]]@KEY]
THRESHOLDS = ((87, 10), (88, 10), (90, 10), (997, 100))


def move(p):
    image = p[WORDS]
    signs = np.ones(len(WORDS), int)
    for i, j in combinations(range(3), 2):
        signs[image[:, i] > image[:, j]] *= -1
    image[:, :3].sort(axis=1)
    return c.matrix((INDEX[image@KEY], signs))


def exchange(i, j):
    p = np.arange(12)
    p[i], p[j] = j, i
    return move(p)


@cache
def source(phase=False):
    """Unnormalized incoming rails in Z[sqrt(5)]. Each column has divisor 3 sqrt(3840)."""
    adj = c.angular.w.ob.marker.geometry()[0].astype(int)
    opposite = c.angular.w.ob.chamber()[2]
    x = (np.eye(12, dtype=int)-np.eye(12, dtype=int)[opposite])[:, rail.PORTS]
    y = adj@x

    def wedge(a, b):
        i, j, k = c.TRIPLES.T
        return (a[j]-a[i])*(b[k]-b[i])-(a[k]-a[i])*(b[j]-b[i])

    a = 5*wedge(*x.T)+wedge(*y.T)
    b = wedge(x[:, 0], y[:, 1])+wedge(y[:, 0], x[:, 1])
    assert a@a+5*(b@b) == 3840 and a@b == 0
    clear = ~np.isin(WORDS[:, [0, 1, 2, 4]], rail.PORTS).any(axis=1)
    masks = clear[:, None] & (WORDS[:, 3, None] == rail.PORTS)
    if phase:
        masks = masks*(1-2*np.isin(WORDS[:, 4, None], [2, 6]))
    return np.column_stack([np.repeat(v, 72)[:, None]*masks for v in (a, b)])


@cache
def chamber():
    group, sub = c.angular.actions()
    s = sum(move(p) for p in sub).tocsr()
    assert np.all(s.diagonal() == 1) and np.all(s.indptr[1:] % 12 == 0)
    rows = np.flatnonzero(s.indices[s.indptr[:-1]] == np.arange(len(WORDS)))
    lift = s[:, rows]
    eye = sparse.eye(len(WORDS), dtype=int)
    k = sum(eye-exchange(*e) for e in c.angular.CELL_SEAMS)
    h = k+sum(move(p) for p in group)
    all_pairs = sum(eye-exchange(*e) for e in combinations(range(12), 2))
    t = lift[SWAP][rows]
    assert np.all(t.diagonal() == 0) and np.all(t.getnnz(axis=1) == 1)
    first = np.flatnonzero(t.nonzero()[1] > np.arange(len(rows)))
    reversal = move(c.angular.w.ob.chamber()[2])
    return rows[first], lift[:, first], (h, all_pairs, reversal)


def count_below(h, vectors):
    """Integer congruence. Only the choice of test columns uses floating point."""
    q = np.rint(vectors*2**19).astype(np.int64)
    assert h.shape == q.shape == (660, 660)
    assert abs(h).sum(axis=1).max() <= 104
    assert max(abs(q).sum(0).max(), abs(q).sum(1).max()) <= 30*2**19
    gram, work = q.T@q, q.T@(h@q)
    counts = []
    for a, b in THRESHOLDS:
        m = b*work-a*gram
        diag = np.diag(m)
        assert np.all(2*abs(diag) > abs(m).sum(axis=1))
        counts.append(int(sum(diag < 0)))
    return counts


def overlap(y, probes):
    """Bound the four-type projection on the sum and difference of the rails."""
    assert abs(y).max() < 2**45 and abs(probes).max() < 32
    # Each input rail occupies at most 84 triples with 7 double placements each.
    raw = y@probes
    denom = 15*2*9*3840*sum(int(z)**2 for z in y)
    lo = Fraction(2236067977499789, 10**15)
    assert lo**2 < 5 < (lo+Fraction(1, 10**15))**2
    table = []
    for sign in (1, -1):
        a, b, d, e = (v.astype(object) for v in raw.reshape(-1, 4).T)
        u, v = a+sign*b, d+sign*e
        value = (int(u@u+5*(v@v))+2*lo*int(u@v))/denom
        table.append(round(float(value), 9))
    return table


def certificate():
    rows, base, operators = chamber()
    probes = np.column_stack([move(p)@source() for p in c.angular.actions()[0]])
    results = []
    for sign, target in ((1, [0, 1, 2, 3]), (-1, [0, 0, 0, 1])):
        lift = base+sign*base[SWAP]
        blocks = []
        for op in operators:
            b = op[rows]@lift
            assert (b != b.T).nnz == 0 and (op@lift != lift@b).nnz == 0
            blocks.append(b)
        h, pairs, inversion = blocks
        levels, vectors = np.linalg.eigh(h.toarray())
        counts = count_below(h, vectors)
        assert counts == target
        for energy, v in zip(levels[:counts[-1]], vectors.T[:counts[-1]], strict=True):
            u = np.rint(v*2**44).astype(np.int64)
            assert abs(u).max() < 2**45
            mu = round(float(energy)*10**11)
            price = round(float(v@(pairs@v)))
            parity = round(float(v@(inversion@v)))
            for op, scalar, scale in ((h, mu, 10**11), (pairs, price, 1), (inversion, parity, 1)):
                assert abs(op).sum(axis=1).max() <= 132
                r = (op@u).astype(object)*scale-scalar*u.astype(object)
                assert 10**20*int(r@r) < scale**2*sum(int(z)**2 for z in u)
            entry = dict(sign=sign, twice=mu, pairs=price, parity=parity, rails=overlap(lift@u, probes))
            if price == 40:
                # The same projection and bound with a phase on the original blank.
                changed = np.column_stack([move(p)@source(True) for p in c.angular.actions()[0]])
                entry["phase"] = overlap(lift@u, changed)
            results.append(entry)
    return results


def chebyshev(a, n):
    vals, vec = np.linalg.eigh(a)
    return (vec*np.cos(n*np.arccos(vals)))@vec.conj().T


@cache
def next_line():
    rows, base, (h, _, _) = chamber()
    lift = base+base[SWAP]
    vals, vectors = np.linalg.eigh((h[rows]@lift).toarray())
    v = lift@vectors[:, 1]
    orbit = np.column_stack([move(p)@v for p in c.angular.actions()[0]])
    u, r, _ = np.linalg.svd(orbit, full_matrices=False)
    assert r[3] > 1 and r[4] < 1e-10
    np.testing.assert_allclose(h@u[:, :4], vals[1]*u[:, :4], atol=1e-12, rtol=0)
    return u[:, :4]


@cache
def instrument(half=False, phase=False):
    """Use the whole price projector. Mark either negative."""
    if phase:
        q = next_line()
        nslow, nfast, flip = 29, 117, 1
    else:
        b = np.repeat(c.line_basis(1)/sqrt(8), 8, axis=0)
        q = np.column_stack([sqrt(4/7)*(b+b[SWAP]), sqrt(4/9)*(b-b[SWAP])])
        nslow, nfast, flip = 1153, 24775, -1
    np.testing.assert_allclose(q.T@q, np.eye(q.shape[1]), atol=1e-13)
    a, d = np.split(source(phase), 2, axis=1)
    m = q.T@((a+sqrt(5)*d)/(3*sqrt(3840)))
    negative = np.zeros((len(WORDS), 12), int)
    negative[np.arange(len(WORDS))[:, None], WORDS[:, 3:]] = 1
    op = np.zeros((4, q.shape[1], q.shape[1]))
    for (i, j), row in zip(c.moment.cur.EDGES, c.moment.rows().T/sqrt(30), strict=True):
        diff = negative[:, i]-negative[:, j]
        op += row[:, None, None]*(q.T@(diff[:, None]*(exchange(i, j)@q)))
    if half:
        # A half exchange contributes (1+i)/2 to the swap arm. Only its
        # real part enters the Hermitian compression of the probe.
        op /= 2
    fast = chebyshev(1j*op[3], nfast)
    signs = [flip*fast@chebyshev(1j*a, nslow) for a in op[:2]]
    return m, signs


def joint(marked=False, half=False, phase=False):
    m, signs = instrument(half, phase)
    probs = np.zeros((3, 2, 2, 2))
    for i, a in enumerate(rail.AXES):
        if marked:
            a = np.diag(a.diagonal())
        for j, b in enumerate(signs):
            for r, left in enumerate((a, -a)):
                for s, right in enumerate((b, -b)):
                    effect = (np.eye(len(right))+(right+right.conj().T)/2)/2
                    val = np.trace((np.eye(2)+left.T)@m.T@effect@m).real
                    probs[i, j, r, s] = val/(2*np.sum(m*m))
    np.testing.assert_allclose(probs.sum(axis=(2, 3)), 1, atol=1e-13)
    return probs


def bank(rng, marked=False, half=False, phase=False):
    n = rail.TRIALS
    rate = np.linalg.norm(instrument(half, phase)[0])**2/2
    clear = rail.preparation()[0]
    blank, other, done = rng.multinomial(n, [1-clear, clear-rate, rate])
    pairs = rng.multinomial(done, joint(marked, half, phase).ravel()/6).reshape(3, 2, 2, 2)
    totals = pairs[:2].sum(axis=(2, 3))
    mean = 2*np.trace(pairs[:2], axis1=2, axis2=3)/totals-1
    error = np.sqrt(2*log(128/.01)/totals).sum()
    interval = rail.bracket(done/n, sqrt(log(128/.01)/(2*n)))
    result = dict(blocked=int(blank), refused=int(other), signs=pairs.tolist(),
                  score=rail.bracket(mean.sum()-2*mean[1, 1], error), rate=interval)
    if not marked:
        result["least_rate_lower"] = rail.least_rate(pairs, interval[0])
    return result


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for name in ("00", "11"):
        rail.routes(name)
    rng = np.random.default_rng(SEED)
    return dict(seed=SEED, trials=rail.TRIALS, source=c.delivery(), spectrum=certificate(),
                ordinary=bank(rng), marked=bank(rng, marked=True), half=bank(rng, half=True),
                phase=bank(rng, phase=True), phase_marked=bank(rng, phase=True, marked=True),
                phase_half=bank(rng, phase=True, half=True))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
