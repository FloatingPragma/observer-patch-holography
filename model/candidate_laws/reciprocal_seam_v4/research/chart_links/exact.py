"""An integer matrix certificate for the preparation, multiplicity and spatial action."""

from functools import lru_cache

import numpy as np

from ..charged_words.words import certificate
from ..turn_pairs.vertex import physical
from . import graph


# Multiplication by i and sqrt(5) on coefficients of 1, i, sqrt(5), i sqrt(5).
ONE = np.eye(4, dtype=np.int64)
IM = np.kron(np.eye(2, dtype=np.int64), [[0, -1], [1, 0]])
ROOT = np.kron([[0, 5], [1, 0]], np.eye(2, dtype=np.int64))
DEN = 20*60*80


def block(a, basis=ONE):
    if not np.array_equal(a, np.asarray(a).real.astype(np.int64)):
        raise ValueError("An exact coefficient must be an integer")
    return np.kron(np.asarray(a).real.astype(np.int64), basis)


def product(a, b):
    # The infinity norm controls every partial sum of each entry.
    if int(abs(a).sum(axis=1).max())*int(abs(b).sum(axis=1).max()) >= 2**59:
        raise ArithmeticError("Use more bits for the exact check")
    return a @ b


def check(k, hand=1):
    """Use bridge pairs as coordinates, eliminating the unused half before taking powers."""
    raw, match = graph.contacts(k, hand=hand)
    if not np.array_equal(match, match.conj().T) or np.any(match.real):
        raise ValueError("Expected imaginary reverse weights on the half turns")
    p = block(raw)
    b = block(match.imag, IM)
    full = block(graph.I)
    p2 = product(p, p)
    if (not np.array_equal(product(p, p.T), full)
            or not np.array_equal(product(product(p2, p2), p), -full)
            or not np.array_equal(product(b, b), full)):
        raise ValueError("The chosen returns do not have the signed orders")
    # 10 T for the longest two waves of the signed five-cycle.
    t = 4*full+np.kron((raw+raw.T).astype(np.int64), ONE+ROOT)
    square = (raw @ raw).astype(np.int64)
    t += np.kron(square+square.T, ROOT-ONE)
    if not np.array_equal(product(t, t), 10*t):
        raise ValueError("Ring projection failed")
    # W consists of the even columns of I+B. Its adjoint is the even rows.
    take = block(graph.I[:, ::2])
    w = product(full+b, take)
    adjoint = product(take.T, full+b)
    eye = block(np.eye(graph.N//2))
    if not np.array_equal(product(adjoint, w), 2*eye):
        raise ValueError("Missing or repeated matched address")
    d = product(adjoint, product(t, w))
    u = product(d, d)-20*d
    f = product(product(d, u+60*eye), u+80*eye)
    if np.any(product(d-20*eye, f)):
        raise ValueError("The two filters do not have the specified spectrum")
    # f / DEN is the projection onto eigenvalue 20 of d.
    tr = np.trace(f.reshape(30, 4, 30, 4), axis1=0, axis2=2)
    if not np.array_equal(tr, 2*DEN*ONE):
        raise ValueError("Expected a single doublet")
    image = product(w, f)
    for j in physical():
        l = graph.generator(j, left=True)
        constraint = 2*block(l+l.T)-block(graph.I, ONE+ROOT)
        if np.any(product(constraint, image)):
            raise ValueError("A spatial turn does not act in the measured doublet")
    return dict(word=int(k), hand=hand, trace=int(tr[0, 0]), denominator=DEN, directions=12)


@lru_cache(maxsize=1)
def all_layouts():
    certificate()
    return [check(k, hand) for k, s in graph.choices().items() if s == 3 for hand in (1, -1)]
