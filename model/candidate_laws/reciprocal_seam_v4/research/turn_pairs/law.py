"""One occupied reference. Two layers of signed address moves and their inverse."""

from functools import lru_cache
from math import cos, sin, sqrt
from operator import index

import numpy as np
from scipy.linalg import block_diag, eigh

from ...dynamics import RATE
from ..charged_words.words import N, group

PORTS = 12
DIM = 3
SIDE = 4


def cosets(sign):
    """One port per right quarter orbit, without using a low energy eigenvector."""
    w = group()
    if sign not in (-1, 1):
        raise ValueError("Supply the sign of a right-turn report")
    seen, columns = set(), []
    for j in range(N):
        if j in seen:
            continue
        x = np.zeros(N, complex)
        k = j
        for power in range(4):
            x[k] = (-1j*sign)**power/2
            seen.add(k)
            k = w.table[k, w.first]
        columns.append(x)
    return np.column_stack(columns)


@lru_cache(maxsize=3)
def book(sign=1):
    """Read the whole vertex moves and both senses of each half turn."""
    w = group()
    v = np.eye(N) if sign is None else cosets(sign)
    moves = [v.conj().T @ w.left(j) @ v for j in w.vertices]
    dirs = []
    for j in (w.first, w.second, w.third):
        a = w.left(j)
        dirs.append(.5j*v.conj().T @ (a-a.T) @ v)
    return v, np.asarray(moves), np.asarray(dirs)


def pitch(p):
    p = tuple(map(float, p))
    if len(p) != DIM or not np.isfinite(p).all():
        raise ValueError("Supply three measured pitches")
    return p


def operator(p, *, sign=1, idle=1, directed=True, offset=0.):
    """Use one neutral gain per uniform menu. The diagonal is a path comparison."""
    p = pitch(p)
    _, moves, dirs = book(sign)
    if idle not in (-1, 1):
        raise ValueError("Use one of the two direct path signs")
    eye = np.eye(len(dirs[0]))
    price = RATE*(eye+idle*moves.mean(axis=0))
    travel = sum(cos(x)*eye-1j*sin(x)*d*directed for x, d in zip(p, dirs, strict=True))
    convert = RATE*(eye-travel/DIM)
    h = np.block([[price, convert], [convert.conj().T, -price]])
    return h+float(offset)*np.eye(len(h))


def steps(p):
    """Squared propagation response in address units on the odd sector."""
    a = [1-cos(x) for x in pitch(p)]
    return 2*(sum(a)+a[0]*a[1]+a[0]*a[2]+a[1]*a[2])


def light(sign=1, finite=False):
    """Actual spin columns in the quarter-orbit basis, with a choice of filter."""
    w = group()
    if finite:
        a = np.column_stack([w.prepare(sign, k)[0] for k in (w.unit, w.second)])
    else:
        a = w.inputs(sign)
    return book(sign)[0].conj().T @ a


def split(p, **kwargs):
    """Fill all negative columns. Return the gap on either side of the reference."""
    e = np.linalg.eigvalsh(operator(p, **kwargs))
    n = len(e)//2
    return dict(add=float(e[n]), hole=float(-e[n-1]),
                copies=int(np.count_nonzero(abs(e-e[n]) < 1e-10)),
                floor=float(e[0]))


def modes(p, sign=1, finite=False, **kwargs):
    """Two orthogonal incoming spin labels per band, via spectral projection."""
    u = light(sign, finite)
    h = operator(p, sign=sign, **kwargs)
    sub = block_diag(u, u)
    reduced = sub.conj().T @ h @ sub
    e, w = eigh(reduced)
    prices, vectors = [], []
    for j, k in ((0, 2), (2, 0)):
        v = w[:, j:j+2]
        x = v @ v[k:k+2].conj().T
        a, t = eigh(x.conj().T @ x)
        x = sub @ x @ (t/np.sqrt(a)) @ t.conj().T
        prices.append(float(e[j:j+2].mean()))
        vectors.append(x)
    return np.array(prices), np.array(vectors)


def transport(p, sign=1):
    """Compare one step and the opposite step in each direction on every address."""
    p = pitch(p)
    w = group()
    v = book(sign)[0]
    h = np.zeros((2*N, 2*N), complex)
    for vertex in w.vertices:
        x = np.eye(N)+w.left(vertex)
        h[:N, :N] += x.conj().T @ x/(2*PORTS)
    h[N:, N:] = -h[:N, :N]
    for j, angle in zip((w.first, w.second, w.third), p, strict=True):
        t = 1j*w.left(j)
        for sense in (-1, 1):
            # On the odd inputs these are the two orthogonal direction flags.
            proj = (np.eye(N)+sense*t)/2
            h[:N, N:] += (1-np.exp(-1j*angle*sense))*proj/DIM
    h[N:, :N] = h[:N, N:].conj().T
    embed = block_diag(v, v)
    return RATE*embed.conj().T @ h @ embed


def grid(side=SIDE):
    if index(side) < 2:
        raise ValueError("Use at least two addresses per direction")
    return np.array(list(np.ndindex((side,)*DIM)))*2*np.pi/side


def survey(side=SIDE):
    rows = [split(p) for p in grid(side)]
    bare = split((0.,)*DIM, sign=None)
    other = split((0.,)*DIM, idle=-1, sign=None)
    return dict(unrestricted=bare, reversed_unrestricted=other,
                reversed_odd=split((0.,)*DIM, idle=-1), origin=rows[0],
                next_pitch=min(r["add"] for r in rows[1:]), pitches=len(rows),
                asymmetry=max(abs(r["add"]-r["hole"]) for r in rows))
