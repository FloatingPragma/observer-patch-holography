"""Identify an unordered reading by two phases without comparing panel strengths."""
from math import log

import numpy as np


# Eigenvalue, multiplicity, proposed common denominator of its projector.
MODES = {20: ((1, 5, 12), (0, 4, 10)), 80: ((1, 6, 80), (-1, 6, 160))}


def _rank_bound(matrix):
    """A minor nonzero modulo 101 is also nonzero over the rationals."""
    rows = matrix % 101
    rank = 0
    for col in rows.T:
        nonzero = np.flatnonzero(col[rank:])
        if nonzero.size:
            k = rank + nonzero[0]
            rows[[rank, k]] = rows[[k, rank]]
            rows[rank] = rows[rank]*pow(int(col[rank]), -1, 101) % 101
            rows[rank+1:] -= col[rank+1:, None]*rows[rank]
            rows[rank+1:] %= 101
            rank += 1
    return rank


def modes(edge):
    """Recover the projectors. All certificates after the proposal are integral."""
    n = len(edge)//3
    if n not in MODES or len(edge) != 3*n or np.any(edge < 0) or np.any(edge >= 3*n):
        raise ValueError("Invalid slots")
    homes = np.arange(3*n)//3
    a = np.zeros((n, n), dtype=np.int64)
    a[homes, homes[edge]] = 1
    if (np.any(edge[edge] != np.arange(3*n)) or np.any(a.sum(axis=1) != 3)
            or np.any(np.diag(a))):
        raise ValueError("Invalid links")
    values, basis = np.linalg.eigh(a)
    for lam, rank, den in MODES[n]:
        v = basis[:, np.abs(values-lam) < 1e-8]
        p = np.rint(den*(v @ v.T)).astype(np.int64)
        if (np.any(a @ p != lam*p) or np.any(p != p.T) or np.any(p @ p != den*p)
                or np.trace(p) != den*rank
                or _rank_bound(a-lam*np.eye(n, dtype=np.int64)) != n-rank):
            raise ValueError("Invalid home eigenspace")
        block = p[homes[:, None], homes]
        other = block[edge]
        lifted = 3*(block + other[:, edge]) - lam*(other + block[:, edge])
        scale = den*(9-lam**2)
        if (np.any(lifted @ lifted != scale*lifted)
                or np.trace(lifted) != 2*rank*scale):
            raise ValueError("Invalid slot projector")
        yield lam, 2*rank, lifted, scale


def rotate(x, edge):
    """Three times U, independently of the detector in the first experiment."""
    triples = x.reshape(len(x), -1, 3)
    reflected = 2*np.roll(triples, 1, axis=2)+2*np.roll(triples, -1, axis=2)-triples
    return reflected.reshape(x.shape)[:, edge]


def channel(edge, mode, x, b):
    """Five overlaps and five cosines by an integer recurrence."""
    lam, rank, p, scale = mode
    projected = x.astype(np.int64) @ p
    values = [(projected*b).sum(axis=1), (rotate(projected, edge)*b).sum(axis=1)]
    cosines = [1, lam]
    for seq in (values, cosines):
        for _ in range(3):
            seq.append(2*lam*seq[-1]-9*seq[-2])
    powers = 3**np.arange(5)
    return rank, np.array(values)/(scale*powers[:, None]), np.array(cosines)/powers


def evidence(channels, s, u):
    """Log of a product of nonnegative factors against the competing phase u."""
    weights = [(rank, rows, max(0., cosines[abs(s-u)]))
               for rank, rows, cosines in channels]
    r = sum(rank*(1-c*c) for rank, _, c in weights)
    if r <= 0:
        raise ValueError("No separation")
    y = sum(rows[s]-c*rows[u] for _, rows, c in weights)/r
    z = np.maximum(-1., .3*y)
    return float(np.log1p(z+z*z/2).sum() - len(y)*log(1+.045*1.8/r))


def identify(edge, projectors, x, b):
    """The detector sees a single panel and no true answer or other readings."""
    if (x.shape != b.shape or x.shape[1] != len(edge)
            or not np.isin(x, (-1, 1)).all() or not np.isin(b, (-1, 1)).all()):
        raise ValueError("Require one sign per measured slot")
    channels = [channel(edge, mode, x, b) for mode in projectors]
    weakest = [min(evidence(channels, s, u) for u in range(5) if s != u) for s in range(5)]
    return dict(calls=[s for s, w in enumerate(weakest) if w > log(4000)],
                log_min=[round(w, 6) for w in weakest],
                overlap=[[round(float(y)/rank, 7) for y in rows.mean(axis=1)]
                         for rank, rows, _ in channels])
