"""Lift one-address contacts using only adjacent interchanges of charged seats."""

from itertools import combinations

import numpy as np
from scipy.linalg import block_diag, expm

from ..charged_words.words import group
from ..flux_turns import turns
from . import law, wires


def basis(n, k):
    return list(combinations(range(n), k))


def lift(matrix, k, ports=None):
    """Bring a pair together, transfer a lower, undo the interchanges."""
    n = len(matrix)
    subsets = basis(n, k)
    ids = {x: j for j, x in enumerate(subsets)}
    switch = wires.interchange(turns.sparse() if ports is None else ports)
    out = np.zeros((len(ids),)*2, complex)
    for col, occupied in enumerate(subsets):
        x = [int(j in occupied) for j in range(n)]
        out[col, col] = sum(matrix[j, j] for j in occupied)
        for i in range(n-1):
            for j in range(i+1, n):
                if x[i] == x[j] or matrix[i, j] == 0:
                    continue
                y = x.copy()
                phase = 1.
                for a in range(j-1, i, -1):
                    phase *= switch[2*y[a+1]+y[a], 2*y[a]+y[a+1]]
                    y[a], y[a+1] = y[a+1], y[a]
                y[i], y[i+1] = y[i+1], y[i]
                for a in range(i+1, j):
                    phase *= switch[2*y[a+1]+y[a], 2*y[a]+y[a+1]]
                    y[a], y[a+1] = y[a+1], y[a]
                dest = ids[tuple(np.flatnonzero(y))]
                out[dest, col] = phase*(matrix[j, i] if x[i] else matrix[i, j])
    return out


def minors(columns):
    n, k = columns.shape
    return np.array([np.linalg.det(columns[list(s)]) for s in basis(n, k)])


def pair_of_sites():
    """Two sites along one axis. Hold the other pitches at zero."""
    u = law.light()
    keep = block_diag(u, u)
    blocks = [keep.conj().T @ law.operator((p, 0, 0)) @ keep for p in (0, np.pi)]
    t = np.kron(np.array([[1., 1.], [1., -1.]])/np.sqrt(2), np.eye(4))
    return t @ block_diag(*blocks) @ t.T


def check():
    h = pair_of_sites()
    e, vectors = np.linalg.eigh(h)
    rows = []
    for k in (3, 4, 5):
        y = lift(h, k)
        expected = np.sort([sum(e[list(s)]) for s in basis(len(h), k)])
        v = minors(vectors[:, :k])
        rows.append(dict(filled=k, states=len(v), lowest=float(np.linalg.eigvalsh(y)[0]),
                         residual=float(np.linalg.norm(y @ v-expected[0]*v)),
                         discrepancy=float(np.max(abs(np.linalg.eigvalsh(y)-expected)))))
    # Launch both valence slots at both ends. Retain every joint arrival.
    columns = np.eye(8)[:, [2, 3, 6, 7]]
    start = minors(columns)
    prediction = abs(minors(expm(-3j*h) @ columns))**2
    signed = abs(expm(-3j*lift(h, 4)) @ start)**2
    idle = abs(expm(-3j*lift(h, 4, (group().unit,)*3)) @ start)**2
    j = int(np.argmax(abs(start)))
    return dict(rows=rows, words=basis(8, 4), arrivals=signed.tolist(),
                idle=idle.tolist(), return_rate=float(signed[j]), idle_return=float(idle[j]),
                residual=float(max(abs(prediction-signed))), contrast=float(sum(abs(signed-idle))/2))
