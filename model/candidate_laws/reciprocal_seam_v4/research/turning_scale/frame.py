"""One cap comparison and three pairs of direct and displaced comparisons."""

from itertools import product

import numpy as np
from scipy.linalg import block_diag, expm

from ...dynamics import RATE
from ..two_lane import guide

SIDE = 4
CELLS = SIDE**3
SEATS = 4*CELLS
GRID = np.array(list(product(range(SIDE), repeat=3)))
I = np.eye(4)
Q = guide.LOWER
G = RATE/2


def signs(a, b, c, hand):
    """Signed matching on the four seats 1, i, j and k."""
    return np.array([[0, -a, -b, -c],
                     [a, 0, -hand*c, hand*b],
                     [b, hand*c, 0, -hand*a],
                     [c, -hand*b, hand*a, 0]])


LEFT, RIGHT = [np.stack([signs(*e, hand) for e in np.eye(3)]) for hand in (1, -1)]
B = 1j*LEFT[1]
AXES = LEFT[2] @ RIGHT


def comparisons(wave, q=Q, *, reverse=False, scalar=False):
    """The seven signed unitary routes. Price each sum output separately."""
    phase = guide.cap(q)
    if reverse:
        phase = phase.conjugate()
    yield phase*LEFT[0]
    for angle, a in zip(2*np.pi*np.array(wave)/SIDE, AXES, strict=True):
        yield B
        if scalar:
            yield -np.exp(1j*angle)*B
        else:
            yield -np.cos(angle)*B+np.sin(angle)*a


def block(wave, q=Q, **opts):
    return sum(G*(I+(u+u.conj().T)/2) for u in comparisons(wave, q, **opts))


def physical(q=Q):
    """Route the same comparisons directly on the periodic array."""
    eye = np.eye(CELLS)
    cap = guide.cap(q)*LEFT[0]
    yield np.kron(eye, cap)
    for i, a in enumerate(AXES):
        yield np.kron(eye, B)
        shift = np.roll(eye.reshape((SIDE,)*3+(CELLS,)), 1, axis=i).reshape(eye.shape)
        yield -np.kron(shift+shift.T, B)/2+1j*np.kron(shift-shift.T, a)/2


def columns(wave):
    phase = np.exp(2j*np.pi*(GRID @ wave)/SIDE)/np.sqrt(CELLS)
    return np.kron(phase[:, None], I)


def port(bank, line=0):
    """Choose one of two disjoint cap pairs with a signed phase plate."""
    a, b = I[2*line:2*line+2]
    return (a+1j*(-1)**bank*b)/np.sqrt(2)


def store():
    """Rank-two complete bipartite adjacency and its stationary difference."""
    a = np.ones((7, 7))
    return G*(7*np.eye(14)-np.kron(guide.X, a))


DONOR = np.r_[1., -1., np.zeros(12)]/np.sqrt(2)


def reversal():
    """A signed matching between opposite pitches, or within a fixed pitch."""
    return 1j*LEFT[2]


def reversal_pairs():
    seen = set()
    for k in GRID:
        if tuple(k) in seen:
            continue
        j = -k % SIDE
        seen.update((tuple(k), tuple(j)))
        if np.array_equal(k, j):
            yield [k], reversal()
        else:
            yield [k, j], np.kron(guide.X, reversal())


def across(waves):
    return block_diag(*[block(k)-7*G*I for k in waves])


def turns():
    for q in (*np.eye(4), *(-np.eye(4)), *(.5*np.array(list(product((-1, 1), repeat=4))))):
        yield q[0]*I+signs(*q[1:], -1)


def rotation(u):
    v = np.array([[np.trace(a @ u @ b @ u.T)/4 for b in AXES] for a in AXES])
    if not np.allclose(v, np.rint(v)) or not np.isclose(np.linalg.det(v), 1):
        raise ValueError("This turn does not preserve the address lattice")
    return v.round().astype(int)


def flight(wave, t, **opts):
    return expm(-1j*t*block(wave, **opts))
