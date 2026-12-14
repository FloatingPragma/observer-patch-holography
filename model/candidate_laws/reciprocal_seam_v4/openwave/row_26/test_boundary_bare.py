"""Two-input tomography on the mismatches without a corrective phase.

Use the actual half exchange (I+iS)/(1+i). Condition only on a mismatch,
which occurs with probability 1/3 on every input. For a first basis F,
reply y and two-input operator R, the second input is the unnormalized
block X = <F_y|R|F_y>. The first site now holds the tag x, uniform among
the two labels other than y. In F coordinates let P be the x projector.

The next exchange with X gives the tagged site
    M = (P tr X + X + i[X,P])/2.
The final exchange into the complement blank B=(I-P)/2 gives
    N = (B tr X + M + i[M,B])/2.
Thus N has diagonal (tr X + X_kk)/4. On row x, column k distinct from x
the coefficient of X_xk is (1-i)(1+i/2)/4 = (3-i)/8. The reverse has
its conjugate and the two entries avoiding x have coefficient 1/4.

Average x at fixed y. The y row now has off-diagonal factor (5+i)/16,
the y column its conjugate and the remaining off-diagonals 3/8. Invert
by division and use tr N = tr X to undo the diagonal map.

Vary the final basis independently. The sum of the projected rates
times (projector - I/4) over the twelve rays gives the output block.
Apply the inverse above, then use the same four-basis identity on the
first site to recover R. The sums use rates conditional on each basis
setting, with no extra division by the number of settings. The terminal
colour letters are needed here. Their equality bits alone do not suffice.
"""

from itertools import product

import numpy as np

from . import boundary_read as b

BASES = list(b.guide.bases())


def dual(v):
    return np.outer(v, v.conj()) - b.EYE / 4


def factors(y):
    f = np.full((3, 3), 3 / 8, complex)
    f[y, :] = (5 + 1j) / 16
    f[:, y] = (5 - 1j) / 16
    np.fill_diagonal(f, 1 / 4)
    return f


def undo(out, first, y):
    m = first.conj().T @ out @ first
    x = m / factors(y) - np.trace(m) * b.EYE
    return first @ x @ first.conj().T


def test_bare_blocks_and_inverse():
    reconstructed = np.zeros((81, 81), complex)
    for first in BASES:
        tables = [b.receiver(first, last, correct=False) for last in BASES]
        for y, v in enumerate(first.T):
            block = np.zeros((9, 9), complex)
            keep = np.kron(v[:, None], b.EYE)
            for last, table in zip(BASES, tables, strict=True):
                for w, effect in zip(last.T, table[y], strict=True):
                    # Fix the old first colour and vary the second input.
                    local = keep.conj().T @ effect @ keep
                    block += np.outer(dual(w).ravel(), local.T.ravel())
                    decoder = np.kron(dual(v), undo(dual(w), first, y))
                    reconstructed += np.outer(decoder.ravel(), effect.T.ravel())
            # Test each oriented complex matrix unit in the launch basis.
            for j, k in product(range(3), repeat=2):
                unit = np.outer(first[:, j], first[:, k].conj())
                observed = (block @ unit.ravel()).reshape(3, 3)
                expected = factors(y)[j, k] * unit + (j == k) * b.EYE / 4
                np.testing.assert_allclose(observed, expected, atol=1e-14, rtol=0)
    np.testing.assert_allclose(reconstructed, np.eye(81), atol=3e-14, rtol=0)


def test_tying_the_bases_loses_information():
    # Each tied setting misses either the first coherence or second contrast.
    # Both (I +/- delta)/9 are normalized and positive.
    delta = np.kron([[0, 1, 0], [1, 0, 0], [0, 0, 0]], np.diag([1, -1, 0]))
    for f in BASES:
        tied = b.receiver(f, f, correct=False)
        assert abs(tied.reshape(9, -1) @ delta.T.ravel()).max() < 1e-14
    separate = b.receiver(BASES[1], BASES[0], correct=False)
    gap = 2 * np.trace(separate[0, 0] @ delta) / 9
    np.testing.assert_allclose(gap, 4 / 81, atol=1e-14, rtol=0)
