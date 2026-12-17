"""Settings and calibrated effects, with no input wave or preparation key."""

import numpy as np

from .check import C, N, operation, trees


def menu(held):
    panels = list(trees())
    settings = []
    for j, (sites, _, boundary) in enumerate(panels):
        if held:
            for n in (41, 73, 132, 9, 43):
                for b in range(N):
                    if b not in boundary:
                        settings.append((j, n, b, 3 if n in (9, 43) else -1))
        else:
            for n in range(32):
                settings.extend((j, n, b, -1) for b in boundary)
    central = sites.index(C)
    settings.append((-1, 1, central, -1) if held else (0, 1, central, 0))
    return settings


def real(E):
    i, j = np.triu_indices(N, 1)
    a = E[..., i, j]
    return np.concatenate(
        [
            np.diagonal(E, axis1=-2, axis2=-1).real,
            np.sqrt(2) * a.real,
            np.sqrt(2) * a.imag,
        ],
        axis=-1,
    )


def effects(held, control=False):
    panels = list(trees())
    sites = panels[0][0]
    c = sites.index(C)
    l = sites.index(1119)
    gates = [operation(a) for a in panels] + [operation((sites, [(0, c, l)], []))]
    result = []
    for j, n, b, t in menu(held):
        if control:
            t = -1
        U = gates[j]
        w = np.linalg.matrix_power(U, n - max(0, t))[b]
        E = np.outer(w.conj(), w)
        if t >= 0:
            k = l if t > 0 else c
            idx = np.arange(N) != k
            E[idx, k] = 0
            E[k, idx] = 0
            before = np.linalg.matrix_power(U, t)
            E = before.conj().T @ E @ before
        result.append(E)
    return real(np.stack(result))
