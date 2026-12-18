"""One launched mode on the complete sphere. Both endpoint registers are read."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix, eye, kron
from scipy.sparse.linalg import expm_multiply

from ...reciprocal_seam_v6.geometry import build_wilson_dirac
from ..cell import weights

X = csr_matrix([[0., 1.], [1., 0.]])
Z = csr_matrix([[1., 0.], [0., -1.]])


@dataclass(frozen=True)
class Counts:
    clock: tuple[float, ...]
    parity: tuple[float, ...]


def generator(transport, control, block, *, conversion=1.0):
    """The parity term is a deliberate intervention. Zero is the baseline."""
    if not np.isfinite(control):
        raise ValueError("Invalid parity coupling")
    n = transport.shape[0]
    parity = kron(Z, transport) + control * kron(X, eye(n))
    k = weights()[block][0]
    return (kron(eye(2), parity) + kron(k * Z + conversion * X, eye(2 * n))).tocsr()


def launch(g, control=0.0, *, origin=0, spin=0, block="colour", step=0.016,
           turns=12, connection=True, conversion=1.0):
    """Return all joint count probabilities, including both no-flip outcomes.

    Axes are setting, clock bit, parity bit, receiving home, spin bit.
    """
    if not 0 <= origin < g["n"] or spin not in (0, 1) or step <= 0 or turns < 3:
        raise ValueError("Invalid launch or detector setting")
    d = build_wilson_dirac(g, use_spin_connection=connection)
    h = generator(d, control, block, conversion=conversion)
    source = np.zeros(h.shape[0], complex)
    source[2 * origin + spin] = 1
    vectors = expm_multiply(-1j * step * h, source, start=0, stop=turns, num=turns + 1)
    raw = abs(vectors[1:].reshape(turns, 2, 2, g["n"], 2))**2
    if np.max(abs(raw.sum(axis=(1, 2, 3, 4)) - 1)) > 1e-10:
        raise ArithmeticError("Lost probability in the joint detector")
    return raw


def tally(raw):
    return Counts(
        tuple(map(float, raw[:, 1].sum(axis=(1, 2, 3)))),
        tuple(map(float, raw[:, :, 1].sum(axis=(1, 2, 3)))),
    )


def band_check(g, largest_control, step, *, connection=True):
    """A sufficient anti-aliasing check for the specified source family."""
    if not (0 < step and 0 <= largest_control):
        raise ValueError("Invalid bounds")
    d = build_wilson_dirac(g, use_spin_connection=connection)
    row_bound = float(np.max(abs(d).sum(axis=1)))
    return step * np.hypot(row_bound, largest_control) < np.pi / 2
