"""One charge versus three equal charge readings with unresolved internal states."""

from functools import lru_cache
from itertools import permutations
from math import pi

import numpy as np
from scipy.linalg import expm

from ....base.release import Sector

# Formal token 0 denotes the mobile contrast. Other tokens track a permutation,
# irrespective of the physical letters (which may in fact be identical).
WORDS = tuple(permutations(range(4)))
START = tuple(k for k, w in enumerate(WORDS) if w[0] == 0)
STOPS = (20, 16, 28, 25, 24, 30)
TEST = (4, 11, 29)
SIGN = np.array([1, -1, -1, -1, 2, 0])/6
SYMMETRIC = np.array([1, 1, 1, 1, 2, 0])/6
SCALAR = np.array([1, 1, 1, 1, 1, 0])
# In the order (23), (12), (13), Re(123), Im(123).
# Equality patterns serve as one possible stratification only.
STRATA = np.array([SCALAR, [1, 1, 0, 0, 0, 0], [1, 0, 1, 0, 0, 0],
                   [1, 0, 0, 1, 0, 0], [1, 0, 0, 0, 0, 0]])


def swaps(n):
    rows = np.array(WORDS)
    rows[:, [0, n]] = rows[:, [n, 0]]
    return np.eye(len(WORDS))[[WORDS.index(tuple(row)) for row in rows]]


def cycle(contrast, offset=0., common=0.):
    """Evolve formal permutations on the ordered tree, paying all links throughout."""
    if contrast not in (1, 3, 4):
        raise ValueError("Unregistered charge contrast")
    eye = np.eye(len(WORDS))
    h = np.diag([offset if w[0] == 0 else contrast**2/108 for w in WORDS])
    step = eye
    for j in (1, 2, 3):
        step = expm(-1j*(h+common*eye+(pi/4)*(eye-swaps(j)))) @ step
    return step


def permutation_matrices():
    """Action of slot permutations on the regular representation at launch."""
    triplets = [WORDS[i][1:] for i in START]
    return np.array([np.eye(6)[:, [triplets.index(tuple(w[s-1] for s in p))
                                   for w in triplets]] for p in triplets])


ACTION = permutation_matrices()


def coefficients(effect):
    """Recover the six group coefficients and verify every matrix entry."""
    z = effect[:, 0]
    if np.max(abs(effect-np.einsum("i,ijk->jk", z, ACTION))) > 1e-11:
        raise ArithmeticError("Effect lies outside the exchange algebra")
    if np.max(abs(effect-effect.conj().T)) > 1e-11:
        raise ArithmeticError("Non-Hermitian effect")
    return np.r_[z[[0, 1, 2, 5]].real, 2*z[3].real, -2*z[3].imag]


def effect(unitary, t, site=0):
    """Pull a terminal charge question back to the launch, on all six permutations."""
    rows = [i for i, w in enumerate(WORDS) if w[site] == 0]
    op = np.linalg.matrix_power(unitary, t)[np.ix_(rows, START)]
    return op.conj().T @ op


@lru_cache(maxsize=32)
def reader(contrast, stops=STOPS, site=0, offset=0., common=0.):
    u = cycle(contrast, offset, common)
    return np.array([coefficients(effect(u, t, site)) for t in stops])


def coordinates(rho):
    """The five measurable moments and normalization in the distinct-letter sector."""
    m = np.einsum("kij,ji->k", ACTION, rho)
    return np.r_[m[[0, 1, 2, 5]].real, m[3].real, m[3].imag]


def direct(tag, leaves, stops):
    """Check all four charge questions in the actual v5 tree sector."""
    sector = Sector([(0, j) for j in range(1, 4)], dict(enumerate((tag, *leaves))), [0]*3)
    # The validation words use a unique central stock and one common leaf charge.
    return np.array([abs(sector.evolve(3*t))**2 @ (np.array(sector.words) == tag)
                     for t in stops])


def certify(contrast, stops):
    """Left inverse with an explicit residual check for the five unknowns."""
    a = reader(contrast, stops)[:, 1:]
    inverse = np.linalg.pinv(a)
    err = np.linalg.norm(inverse @ a-np.eye(5), np.inf)
    gain = np.linalg.norm(inverse, np.inf)
    if err+gain*5e-10 >= 1:
        raise ValueError("No certified inverse for these settings")
    return float(err), float(gain)


def missing_question(contrast=4):
    """Two density matrices agree at four stops and differ at a fifth."""
    effects = np.array([effect(cycle(contrast), t) for t in STOPS[:5]])
    probes = np.concatenate(([np.eye(6)], effects))
    basis = probes[:-1].reshape((5, 36)).T
    target = probes[-1].ravel()
    v = target-basis @ np.linalg.lstsq(basis, target, rcond=None)[0]
    v = v.reshape((6, 6))
    v = (v+v.conj().T)/2
    v /= 7*np.linalg.norm(v, 2)
    states = np.array([np.eye(6)/6+s*v for s in (1, -1)])
    answer = np.einsum("tij,sji->st", effects, states).real
    if np.min(np.linalg.eigvalsh(states)) < 0 or np.max(abs(states.trace(axis1=1, axis2=2)-1)) > 1e-10:
        raise ArithmeticError("Invalid preparation")
    return states, abs(answer[0]-answer[1])
