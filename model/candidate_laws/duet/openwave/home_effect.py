"""Interval calibration of the three-score home analyser."""

from itertools import combinations
from math import pi

import numpy as np

from .. import candidate as duet
from . import current

READERS = ((0, -1), (0, 1), (5, 1), (5, -1))
KEEP = [0, 11, 3, 13, 5, 9, 18, 17, 8]
PAIRS = tuple(combinations(range(3), 2))


def coordinates(columns):
    """Populations followed by twice the real and imaginary coherences."""
    coeff = [z.real**2 + z.imag**2 for z in columns]
    for i, j in PAIRS:
        x, y = columns[i], columns[j]
        coeff.extend(
            (x.real * y.real + x.imag * y.imag, x.imag * y.real - x.real * y.imag)
        )
    return np.array(coeff, dtype=object)


def native_matrix():
    """Independent numeric reference from the native pulses and prepared rays."""
    identity = np.eye(5, dtype=complex)
    u = duet.pulse(0, pi / 6) @ (identity[:, 0] + identity[:, 3])
    basis = np.stack([np.where(duet.GROUP == g, u, 0) for g in duet.LEVELS], axis=1)
    basis /= np.linalg.norm(basis, axis=0)
    M = np.diag(np.exp((-0.5 + 1j) * (3 - duet.SCORES) / 16))
    link = np.diag(np.exp(1j * np.array([1 / 9] * 3 + [-1 / 6] * 2)))
    analyser = duet.basis(1).conj().T
    transfers = [
        link @ duet.pulse(1, -pi / 6) @ M @ duet.pulse(p, sign * pi / 6) @ M @ basis
        for p, sign in READERS
    ]
    filters = [
        np.sqrt((1 - duet.STRENGTH) / 3 + duet.STRENGTH * (duet.GROUP == g))
        for g in duet.LEVELS
    ]

    def probabilities(ray):
        return np.concatenate(
            [
                sum(abs(analyser @ (f * (V @ ray))) ** 2 for f in filters)
                for V in transfers
            ]
        )

    rays = np.eye(3, dtype=complex)
    columns = [probabilities(ray) for ray in rays]
    for i, j in PAIRS:
        average = (columns[i] + columns[j]) / 2
        for phase in (1, 1j):
            columns.append(
                probabilities((rays[i] + phase * rays[j]) / np.sqrt(2)) - average
            )
    return np.stack(columns, axis=1)


def exact_matrix():
    turns, _, _, analyser = current.frame()
    iv = turns[0, 1][0, 0].ctx
    assert iv.dps == 45
    j = iv.mpc(0, 1)
    gamma = (3 + iv.sqrt(5)) / 2
    ready = np.diag(
        [iv.exp((j - iv.mpf(1) / 2) * (3 - g) / 16) for g in (0, 1, 1, gamma, gamma)]
    )
    link = np.diag([iv.exp(j / 9)] * 3 + [iv.exp(-j / 6)] * 2)
    u = turns[0, 1] @ np.array([1, 0, 0, 1, 0], dtype=object)
    columns = []
    for group in duet.LEVELS:
        projected = np.array(
            [x if g == group else 0 for x, g in zip(u, duet.GROUP, strict=True)],
            dtype=object,
        )
        norm = iv.sqrt(sum(x.real**2 + x.imag**2 for x in projected))
        assert norm > 0
        columns.append(projected / norm)
    basis = np.stack(columns, axis=1)
    filters = [
        np.diag([iv.sqrt(iv.mpf(11 if g == group else 2) / 15) for g in duet.GROUP])
        for group in duet.LEVELS
    ]
    rows = []
    for port, sign in READERS:
        V = link @ turns[1, -1] @ ready @ turns[port, sign] @ ready @ basis
        filtered = [analyser @ f @ V for f in filters]
        for tag in range(5):
            rows.append(sum(coordinates(a[tag]) for a in filtered))
    return iv, np.array(rows, dtype=object)


def infnorm(rows):
    return max(sum(abs(x) for x in row).b for row in rows)


def certified():
    """Return the calibration with a checked interval inverse bound below 200."""
    iv, exact = exact_matrix()
    matrix = np.vectorize(current.midpoint, otypes=[float])(exact)
    np.testing.assert_allclose(matrix, native_matrix(), atol=1e-12, rtol=0)
    inverse = np.vectorize(iv.mpf, otypes=[object])(np.linalg.inv(matrix[KEEP]))
    residual = infnorm(np.eye(9, dtype=object) - inverse @ exact[KEEP])
    assert residual < 1
    gain = infnorm(inverse) / (1 - residual)
    assert gain < 200
    return matrix
