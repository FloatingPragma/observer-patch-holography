"""One comparison of a vertex route, a change of charge frame and a neutral finger."""

from functools import lru_cache
from operator import index

import numpy as np
from scipy.linalg import block_diag

from ... import cell
from ...dynamics import RATE, Sector
from ..charged_words.words import N, group
from ..turn_pairs import law, vertex
from . import axis


@lru_cache(maxsize=4)
def tick(count):
    """Three matched intervals, with the unused comparisons parked at zero field."""
    s = Sector([(0, 1)], {0: 4, 1: 0}, [0])
    x = np.array([1., -1.])/np.sqrt(2)
    if not 0 <= index(count) <= 3:
        raise ValueError("Read the signed cut modulo four")
    y = s.evolve(count, x)
    z = np.vdot(x, y)
    if np.linalg.norm(y-z*x) > 1e-12:
        raise ValueError("The charge finger retained a copy")
    return complex(z)


def phase(label, mechanism):
    """Multiplicative factor on the turned path, before the idle comparison."""
    if label not in cell.LABELS:
        raise ValueError("Supply a v4 single")
    if mechanism == "word":
        return group().charts[axis.fixed()[1]][label-1, label-1].conjugate()
    if mechanism == "cut":
        return tick(int(cell.Q[label-1]) % 4)
    if mechanism == "none":
        return 1.
    raise ValueError("Unknown return mechanism")


@lru_cache(maxsize=36)
def price(label=5, mechanism="cut", command=True, reverse=False):
    """Average of the actual difference-port prices on all address inputs."""
    w = group()
    h = axis.fixed()[-1 if reverse else 1]
    direct = np.eye(N)
    shift = w.right(h) if command else direct
    z = phase(label, mechanism)
    result = np.zeros((N, N), complex)
    for k in vertex.physical():
        delta = direct-z*w.left(k) @ shift
        result += RATE*(delta.conj().T @ delta)/24
    result.setflags(write=False)
    return result


def release(p, **kwargs):
    """At even parity split each step equally. No directional flag is supplied there."""
    w = group()
    transfer = np.zeros((N, N), complex)
    for k, x in zip((w.first, w.second, w.third), law.pitch(p), strict=True):
        t = w.left(k)
        flag = .5j*(t-t.T)
        for side in (-1, 1):
            transfer += RATE*(1-np.exp(-1j*side*x))*(np.eye(N)+side*flag)/6
    m = price(**kwargs)
    return np.block([[m, transfer], [transfer.conj().T, -m]])


def fibre(label=5):
    """Reconstruct the measured axis orbits directly, without a right-sign projection."""
    w = group()
    cols = np.zeros((N, N//4), complex)
    for j, row in enumerate(axis.classes()):
        for slot, x in enumerate(row):
            h = axis.fixed()[slot]
            cols[x, j] = w.charts[h][label-1, label-1].conjugate()/2
    return cols


def alignment():
    """Relabel the right axis only. All left chart operations are preserved."""
    w = group()
    h = axis.fixed()[1]
    k = next(x for x in range(N) if w.table[h, x] == w.table[x, w.first])
    # R_k maps input g to gk. Therefore R_k R_h = R_first R_k.
    return w.right(k).T @ law.cosets(1)


def report(**kwargs):
    w = group()
    e, v = np.linalg.eigh(price(**kwargs))
    occupied = int(sum(e < e[0]+1e-10))
    x = v[:, :occupied]

    def response(a):
        return complex(np.trace(x.conj().T @ a @ x)/occupied)

    r = response(w.right(axis.fixed()[1]))
    return dict(minimum=float(e[0]), dimension=occupied, next=float(e[occupied])
                if occupied < N else None, central=response(w.z).real, right=[r.real, r.imag])


def compare():
    v = alignment()
    chart = fibre()
    z = block_diag(v, v)
    error = max(np.linalg.norm(release(p) @ z-z @ law.operator(p)) for p in law.grid())
    return dict(cut=[report(label=j) for j in cell.LABELS],
                word=[report(label=j, mechanism="word") for j in cell.LABELS],
                idle=report(mechanism="none"), no_shift=report(command=False),
                reverse=report(reverse=True), error=float(error),
                projector=float(np.linalg.norm(v @ v.conj().T-chart @ chart.conj().T)))
