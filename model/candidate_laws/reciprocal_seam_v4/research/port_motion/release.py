"""Signed home-to-tip swaps across parallel guides with the original occupied B seats."""

from math import sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..balanced_tip.contact import Tip
from ..matched_supply import rail
from ..pair_guide import exchange, source
from . import ports, predict


def wires():
    """Enumerate local changes and the worst-case fluxes on a binary fan of twelve guides."""
    lengths = []

    def certify(k):
        # The whole bank holds 24 or 25 stocks. Every subtree here has at most six leaves.
        length = max(2*k, min(6*k, 25)-2*k)
        lengths.append(length)
        if k > 1:
            certify(k//2)
            certify(k-k//2)

    certify(6)
    certify(6)
    sites = np.arange(64)[:, None] >> np.arange(6) & 1
    a, b, c = sites.reshape(64, 3, 2).sum(axis=2).T
    fields = np.stack((a+b+c-2, b+c-2, b+c-1, c), axis=1)
    for i, row in enumerate(fields):
        for j in range(6):
            if sites[i, j]:
                continue
            change = fields[i+(1 << j)]-row
            if not np.array_equal(change, [1, int(j >= 2), int(j >= 2), int(j >= 4)]):
                raise ValueError("Nonlocal spine payment")
    lengths += list(map(int, abs(fields[:, 1:]).max(axis=0)))*12
    paid = {j: rail.certify(j) for j in set(lengths)}
    return dict(links=len(lengths), peak=max(lengths), lengths=lengths,
                holders=sum(paid[j]["holders"] for j in lengths))


def generator(side, *, held=False, links=None, reverse=False, settings=None):
    """Seat-major order. Connect every home to the five neighbouring tips."""
    u = ports.prepare(side)[0] if links is None else links
    degree = np.count_nonzero(u, axis=0)
    if (u.shape != (12, 12) or degree[0] == 0 or np.any(degree != degree[0])
            or np.linalg.norm(u-u.conj().T) > 1e-10
            or np.max(abs(abs(u[u != 0])-1)) > 1e-10):
        raise ValueError("Require a regular reversible port comparison")
    edge = RATE/degree[0]
    h = np.zeros((72, 72), complex)
    if settings is None:
        settings = ((1, -2, 0), (3, 1, -1))[side]
    if len(settings) != 3:
        raise ValueError("Require three branch settings")
    for j, f in enumerate(settings):
        i = 24*j
        step = Tip(np.array([0, 1]), j % 2, f, 3).delta.sum()
        for p, r in zip(*np.nonzero(u), strict=True):
            home, tip = i+p, i+12+r
            h[home, home] += (-1)**j*edge
            h[tip, tip] += (-1)**j*edge
            h[tip, home] -= edge*u[r, p]
            h[home, tip] -= edge*u[r, p].conjugate()
        for p in range(12):
            h[i+12+p, i+12+p] += step/PHASE_DENOMINATOR
        if j and not held:
            for r in range(24):
                k = i+r
                h[k, k-24] = h[k-24, k] = RATE*(-1)**(j-1+(r//12)*(not reverse))
    return h


def local_density(book, x):
    """Trace the partner by contracting the actual signed stock deletion maps."""
    cut = []
    for i in range(6):
        ids = np.flatnonzero(book.occupied[:, i])
        v = np.zeros((64, x.shape[1]), complex)
        signs = 1-2*(book.occupied[ids, :i].sum(axis=1) % 2)
        v[book.words[ids] ^ (1 << i)] = signs[:, None]*x[ids]
        cut.append(v.ravel())
    v = np.array(cut)
    return v @ v.conj().T


def launch(pair, load, side):
    """Recombine at the near contact. Leave the two remote stocks unobserved."""
    x, y = pair.launch(load)
    blank, occupied = pair.arms[side]
    x = (x.T if side else x)/np.linalg.norm(x)
    y = (y.T if side else y)/np.linalg.norm(y)
    z = exchange.separate(occupied, y)
    rho = z @ z.conj().T
    base = local_density(blank.book, source.rotate(blank) @ x)
    full = local_density(occupied.book, source.rotate(occupied) @ y)
    if np.linalg.norm(full-base-np.pad(rho, ((0, 4), (0, 4)))) > 1e-10:
        raise ValueError("Unmatched spectator occupations")
    background = np.diag(np.repeat([0., 0., 1., 1., 0., 0.], 12)).astype(complex)
    pos = 12*np.arange(6)+predict.START
    background[np.ix_(pos, pos)] = base
    return background, z


def channel(p, start=predict.START):
    return p[:, start]/np.linalg.norm(p[:, start])


def load_near(background, z, v):
    extra = np.kron(z @ z.conj().T, np.outer(v, v.conj()))
    return background+np.pad(extra, ((0, 48), (0, 48)))


def positions(op, t, blank, charged):
    u = expm((-1j*t)*op)
    # Choose one seat of the indicated home and tip fairly on each trial.
    return np.array([np.diag(u @ x @ u.conj().T).real.reshape(3, 2, 12).mean(axis=1)
                     for x in (blank, charged)])


def middle(op, background, v):
    """Three near inputs. Read both recombined middle seats at one count."""
    u = expm(-1j*op)
    read = np.kron(np.eye(2), v.conj()) @ u[24:48]
    rates = []
    for a in (np.array([1., 0.]), np.array([0., 1.]), np.ones(2)/sqrt(2)):
        charged = load_near(background, a[:, None], v)
        rates.append([np.trace(read @ x @ read.conj().T).real/2 for x in (background, charged)])
    return np.array(rates)
