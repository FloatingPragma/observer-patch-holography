"""Interfere two matched placements of the same charged angular excitation."""

from functools import cache
import json
from math import comb, sqrt

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
import sympy as sp

from . import weak_drift as d, weak_live as live

f = d.f
SEED = d.SEED+1
ROTATION = live.ROTATION
SITES = np.r_[12+ROTATION, ROTATION, 25, 24, 27, 26, 29, 28]
MIRROR = f.INDEX[tuple(SITES[f.WORDS].T)]
TIMES = (0, 6, 12, 18)
FIRST = 11
LIMIT = FIRST


def basis():
    """An integer basis of both odd lines. Pair indices 0, 1, 3, 4 span each."""
    h, c, lift = (a.astype(np.int64) for a in f.w.chamber())
    if (not np.array_equal(c@c, 30*c) or np.trace(c) != 240
            or not np.array_equal(c, c.T) or not np.array_equal(h@c, c@h)):
        raise ArithmeticError("Check angular selection")
    raw = lift@c
    split = lift@(10*c-h@c)
    ids = [0, 1, 3, 4]
    t = np.column_stack((raw[:, ids], split[:, ids]))
    if (not sp.Matrix(t.T@t).det() or not np.array_equal(10*split-split@h, 10*raw)):
        raise ArithmeticError("Check angular basis")
    return t, raw, split


def integer_powers(t):
    """Bound each sparse multiplication before it runs, in units of 2K."""
    doubled = 2*f.generator()
    h = doubled.astype(np.int64)
    if (doubled != h).nnz:
        raise ArithmeticError("Nonintegral exchange")
    norm = int(abs(h).sum(axis=1).max())
    vectors = [f.lift(0, t)]
    for _ in range(LIMIT):
        if norm*int(abs(vectors[-1]).max()) >= 2**63:
            raise OverflowError("Unsafe exchange power")
        vectors.append(h@vectors[-1])
    return vectors


def moments(t):
    """A-to-B amplitude and both position moments, with B in its matched frame."""
    a = integer_powers(t)
    b = [v[MIRROR] for v in a]
    # Envelope for every product at total order <= LIMIT. Python integer bounds.
    envelope = [abs(v).max(axis=1).astype(object) for v in a]
    cap = np.zeros(len(MIRROR), dtype=object)
    bound = 0
    for i, row in enumerate(envelope):
        cap = np.maximum(cap, row[MIRROR])
        bound = max(bound, envelope[LIMIT-i]@cap)
    # |3D| <= 4, |3X| <= 3. Use Python integers for the binomial sum.
    if bound*4 >= 2**63 or max(int(v.max()) for v in envelope)*4 >= 2**63:
        raise OverflowError("Unsafe moment")
    result = []
    for n in range(LIMIT+1):
        block = [(a[0].T@b[n]).astype(object)]
        for y in (f.SINGLES, 3*f.LOWERS-f.SINGLES):
            block.append(sum((-1)**k*comb(n, k)*(a[k].T@(y[:, None]*b[n-k])).astype(object)
                             for k in range(n+1)))
        result.append(block)
    return np.array(result)


def service(t, raw, split):
    """Project the first two signed services and the final lower, up to scale."""
    ob = f.w.ob
    adj = ob.marker.geometry()[0].astype(np.int64)
    eye = np.eye(12, dtype=np.int64)
    odd = eye-eye[ob.chamber()[2]]

    def issue(unit):
        u = unit[2]-unit[8]
        return [u[k if j == 0 else j]-u[i] if 0 in (j, k) else 0 for i, j, k in f.w.WORDS]

    inputs = np.column_stack([issue(odd), issue(adj@odd)])
    pair = f.w.chamber()[2].T@inputs
    columns = np.column_stack([raw@pair, split@pair])
    gram = sp.Matrix(t.T@t)
    coordinates = gram.inv()@sp.Matrix(t.T@columns)
    if sp.Matrix(t.tolist())@coordinates != sp.Matrix(columns.tolist()):
        raise ArithmeticError("Incomplete projection")
    q = coordinates@sp.Matrix([1, 1/sp.sqrt(5), 1/sp.sqrt(10), 1/sp.sqrt(50)])
    return q, (q.T@gram@q)[0]


@cache
def certificate():
    t, raw, split = basis()
    blocks = moments(t)
    if np.any(blocks[:FIRST]):
        raise ArithmeticError("Earlier phase response")
    q, norm = service(t, raw, split)
    low = sp.eye(4).col_join(sp.eye(4)/sp.sqrt(10))
    result = {}
    for name, block in zip(("amplitude", "load", "negative"), blocks[FIRST], strict=True):
        matrix = sp.Matrix(block)
        value = sp.simplify((q.T@matrix@q)[0]/norm)
        projected = sp.simplify(low.T@matrix@low)
        result[name] = dict(rank=int(projected.rank()), numerator=str(value),
                            coefficient=float(value))
    return result


def modular(n):
    """Two higher moments suffice to separate three reports, even with live pricing."""
    p = 1009

    def root(k):
        return next(i for i in range(1, p) if i*i % p == k)

    r5, r10 = root(5), root(10)
    h, c, z = (x.astype(np.int64) for x in f.w.chamber())
    ob = f.w.ob
    adj = ob.marker.geometry()[0].astype(np.int64)
    eye = np.eye(12, dtype=np.int64)
    odd = eye-eye[ob.chamber()[2]]
    u = (odd[2]-odd[8])@(r5*eye+adj)
    src = np.array([u[k if j == 0 else j]-u[i] if 0 in (j, k) else 0 for i, j, k in f.w.WORDS])
    q = ((r10+10)*c-h@c)*pow(3960*r10, -1, p) % p

    def project(v):
        return z@(q@(z.T@v % p) % p) % p

    v = project(src)
    norm = int(v@v) % p
    if not norm or not np.array_equal(project(v), v):
        raise ArithmeticError("Invalid projected source")
    full = 16*f.generator()
    if n:
        full += diags(16*live.electric(n))
    h = full.astype(np.int64)
    if (h != full).nnz:
        raise ArithmeticError("Check exchange units")
    powers = [f.lift(0, v)]
    for _ in range(13):
        powers.append((h@powers[-1]) % p)
    b = [x[MIRROR] for x in powers]
    y = f.SINGLES
    charge = (3*f.LOWERS-y, y-f.LOWERS, f.LOWERS)[n]
    result = []
    for m in (11, 13):
        row = np.zeros(3, dtype=np.int64)
        for j in range(m+1):
            a, t = powers[j], b[m-j]
            flag = a[live.DST]@project(t[live.DST])
            row += (-1)**j*comb(m, j)*np.array([a@(y*t), a@(charge*t), flag])
        result.append(row % p)
    cross = np.cross(*result) % p
    if not cross.all():
        raise ArithmeticError("Need distinct time dependences")
    return dict(roots=[r5, r10], norm=norm, moments=np.array(result).tolist(), cross=cross.tolist())


def launch(n):
    rate, local = live.launch(n) if n else f.source()
    a = f.lift(0, local)
    return rate, np.column_stack((a, a[MIRROR]))


def read(rng, columns, rate, n, marked=False):
    """For either control flag retain both signs, all mouth reports and all misses."""
    line = f.lift(1, f.star.basis())
    rows, velocities, errors = [], [], []
    success, radius = [], []
    for sign in (1, -1):
        z = columns*np.array([1., sign*1j])/sqrt(2)
        if not marked:
            z = z.sum(axis=1, keepdims=True)
        pair = d.detector(rng, z, rate/2)
        # On the one-lower partner, the minority label carries the charge.
        charge = (d.SCORES[1], [0, 1, 0], [0, 0, 1])[n]
        scores = np.vstack((d.SCORES[0], charge))
        v, e = d.analyse(pair, scores)
        velocities.append(sign*v)
        errors.append(e)
        shots = d.launches(rng, rate/2)
        p = float(np.linalg.norm(line.T@z)**2)
        k = int(rng.binomial(shots, p))
        rows.append(dict(mouth=pair, line=[shots-k, k]))
        success.append(sign*k/shots)
        radius.append(f.interval(0, shots)[1])
    return dict(banks=rows,
                velocity=d.bounds(sum(velocities)/2, sum(errors)/2),
                line=d.bounds(sum(success)/2, sum(radius)/2))


@cache
def experiment(n):
    rng = np.random.default_rng(SEED+10*n)
    rate, cols = launch(n)
    h = f.generator()
    if n:
        h = h+diags(live.electric(n))
    opening = cols.T@(h@cols)
    rows = {}
    t0 = 0
    for t in TIMES:
        if t != t0:
            cols = expm_multiply((-1j*(t-t0))*h, cols)
        t0 = t
        rows[t] = dict(coherent=read(rng, cols, rate, n), marked=read(rng, cols, rate, n, True))
    return dict(seed=SEED+10*n, trials=d.BATCHES*f.TRIALS, launch_rate=rate,
                initial_energy=opening.tolist(), separation=modular(n), contrasts=rows)


def run():
    return dict(moments=certificate(), parked=experiment(0),
                partner=experiment(1), live=experiment(2))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
