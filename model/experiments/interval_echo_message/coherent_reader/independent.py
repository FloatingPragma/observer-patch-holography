"""Pair-space verification from raw seams, with first-negative branch weights."""
from fractions import Fraction
from functools import lru_cache
import math
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix

EDGE = Path(__file__).resolve().parents[3] / "executable_model/carriers/FEDERATION_LEVEL0.npz"
TAIL = 2 * 11**81 / math.factorial(81) * math.exp(121 / 82) / (1 - 11 / 82)
# Binary64 forward-error budget; derivation and assumptions in README.
STEP_ERROR = 4e-8
MASS_ROUND = 2e-11


def success_error(n):
    # Rejected full vectors at steps 1..n and two terminal live blocks.
    e = np.arange(1, n + 1) * STEP_ERROR
    mass_errors = (2 + e) * e + MASS_ROUND
    return float((mass_errors.sum() + 2 * mass_errors[-1]) / 2 + MASS_ROUND)


@lru_cache(maxsize=1)
def coefficients():
    coeff = []
    for k in range(81):
        term = Fraction(11**k, math.factorial(k))
        total = term
        for m in range(1, 101):
            term *= Fraction(-121, m * (m + k))
            total += term
        assert abs(term) < Fraction(1, 10**60)
        coeff.append((1 if k == 0 else 2) * (-1j)**k * float(total))
    assert sum(map(abs, coeff)) < 10
    return coeff


def operators(strength):
    with np.load(EDGE, allow_pickle=False) as data:
        a, b = data["edges"].T
    adj = coo_matrix((np.ones(2 * len(a)), (np.r_[a,b], np.r_[b,a])),
                     shape=(240,240)).tocsr()
    contact = adj.toarray()
    degree = contact.sum(axis=1)
    assert contact.max() == 1 and degree.max() <= 6 and not np.diag(contact).any()
    diagonal = strength * (degree[:,None] + degree[None,:] - contact) / 2 - 32 * contact

    def apply(psi):
        hops = adj @ psi + (adj @ psi.T).T + contact * psi.T
        out = ((diagonal + 10) * psi - strength * hops / 2) / 22
        np.fill_diagonal(out, 0)
        return out
    return apply


def flight(apply, psi):
    c = coefficients()
    a, b = psi, apply(psi)
    result = c[0] * a + c[1] * b
    for k in range(2, 81):
        a, b = b, 2 * apply(b) - a
        if np.linalg.norm(b) > 1.01:
            raise ValueError("recurrence norm outside roundoff budget")
        result += c[k] * b
    return result


def trajectories(strength, sources=(82,74,72,77,182,184), hand=2, ticks=4):
    apply = operators(strength)
    for source in sources:
        psi = np.zeros((240,240), complex)
        psi[hand, source] = 1
        failed = []
        for n in range(1, ticks+1):
            whole = flight(apply, psi)
            live = whole[hand].copy()
            whole[hand] = 0
            failed.append(np.vdot(whole, whole).real)
            yield (source, n), (live, np.array(failed))
            psi.fill(0)
            psi[hand] = live


def optimal(v, w, flags0, flags1):
    # Stable rank-two formula: discriminant = (a-b)^2 + 4 ||v wedge w||^2.
    a, b = np.vdot(v,v).real, np.vdot(w,w).real
    wedge = np.outer(v,w) - np.outer(w,v)
    norm = np.hypot(a-b, 2 * np.linalg.norm(np.triu(wedge, 1)))
    return .5 + .25 * (abs(flags0-flags1).sum() + norm)
