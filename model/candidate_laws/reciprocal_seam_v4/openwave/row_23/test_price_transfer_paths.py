"""Check transferred rates by propagating both guides with changed coefficients."""

from itertools import permutations
from math import pi, sin

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from ...research.registered_persistence import quartet
from . import price_transfer as t

# The path formulas also apply outside the positive, small-angle inversion.
CASES = ((pi / 4, 1 / 108), (0.18, 0.11), (0.75, 0.29), (1.2, -0.34), (2.1, 0.07))


def test_first_arrival_and_gap():
    # Factor out the jointly measured feeder. The upper at 3 after B can
    # equivalently be specified before the disjoint visit on positions 1,2.
    words = sorted(set(permutations((0, 0, 1, 4))))
    w = np.array(words)
    eye = np.eye(len(words))
    moves = []
    for j in range(3):
        swap = w.copy()
        swap[:, [j, j + 1]] = w[:, [j + 1, j]]
        moves.append(eye[[words.index(tuple(v)) for v in swap]])
    for g, chi in CASES:
        for e in (0, -3):
            cuts = e + np.cumsum(w == 1, axis=1)
            x = eye[words.index((0, 0, 1, 4))]
            for count in range(2, 10):
                h = np.diag(chi * (cuts**2).sum(axis=1))
                if count % 4:
                    h += g * (eye - moves[count % 4 - 1])
                x = expm(-1j * h) @ x
                if count < 9:
                    assert np.linalg.norm(x[w[:, 0] == 4]) < 1e-13
            arrival = np.sum(abs(x[w[:, 0] == 4]) ** 2)
            gap = np.sum(abs(x[(w[:, 0] == 4) & (w[:, 1] == 0)]) ** 2)
            p = t.flip(g, chi / g, 2 * e + 1)
            assert abs(arrival - p * sin(g) ** 4) < 1e-13
            assert arrival > 0 and abs(gap / arrival - (1 - p**2)) < 1e-13


def test_first_connected_star_gap():
    _, _, s = quartet.source()
    launch, _ = quartet.instrument(s)
    field = np.asarray(s.fluxes)
    target = (field == (0, 0, 3, -1, -1, 3, 0)).all(axis=1)
    for g, chi in CASES:
        v = launch
        for layer in s.layers[:3]:
            h = diags(chi * (field**2).sum(axis=1) + len(layer) * g)
            for k in layer:
                h -= csr_matrix(
                    (np.full(len(v), g), (np.arange(len(v)), s.swaps[k])),
                    shape=h.shape,
                )
            v = expm_multiply(-1j * h, v)
        p, u, z = (t.flip(g, chi / g, d) for d in (1, 8, 9))
        assert abs(np.sum(abs(v[target]) ** 2) - (1 - p) ** 2 * u * z) < 1e-13
