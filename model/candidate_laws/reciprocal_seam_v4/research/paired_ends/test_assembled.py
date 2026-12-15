"""Cross-check the one-count inference on the full path and altered contacts."""

from math import pi, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from . import assembled, guide, read


def test_single_count_bounds():
    rows, counts = assembled.replay()
    assert sum(4*len(data) for data in counts) <= assembled.BUDGET
    size = len(guide.DEPTHS)
    for n, result, changed in zip(guide.DEPTHS, rows[:size], rows[size:], strict=True):
        assert result["n"] == changed["n"] == n
        assert changed["price"][1] < result["price"][0]
        for ratio, row in ((2, result), (3, changed)):
            assert row["near"][0] < pi/16 < row["near"][1]
            assert row["far"][0] < ratio*pi/16 < row["far"][1]
            # Direct SVD of the scaled inverse, independent of the two bounds.
            i = np.arange(n)
            power = np.minimum(i[:, None]-i-(n-1), 0)
            inverse = np.tril(np.power(float(ratio), power))
            line = (pi/16)*float(ratio)**(1-n)/np.linalg.svd(inverse, compute_uv=False)[0]
            assert row["price"][0] < line < row["price"][1]


def test_isolated_blind_spot_and_full_guide():
    n = 8
    for active in np.eye(2*n-1, dtype=bool):
        assert np.array_equal(assembled.contacts(active), assembled.contacts(active, control=True))
    active = np.ones(2*n-1, dtype=bool)
    u = expm(-1j*guide.matrix(n))
    path = np.arange(4*n).reshape(2, n, 2).transpose(1, 0, 2).ravel()
    expected = assembled.local_amplitudes(assembled.contacts(active))
    for j, value in enumerate(expected):
        block = u[np.ix_(path[2*j+2:2*j+4], path[2*j:2*j+2])]
        assert np.max(abs(block+1j*value*np.eye(2))) < 1e-12


def test_mixed_spin_and_split_prices():
    rng = np.random.default_rng(2160)
    n = 8
    h = np.zeros((4*n, 4*n), dtype=complex)
    inputs = np.array([[1, 0], [0, 1], [1, 1], [1, 1j]], dtype=complex).T
    inputs[:, 2:] /= sqrt(2)
    for j in range(2*n-1):
        rotation = np.linalg.qr(rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)))[0]
        block = (pi/16)*(1+j%2)*rotation @ np.diag([1., 1.002])
        h[2*j+2:2*j+4, 2*j:2*j+2] = block
    h += h.conj().T
    u = expm(-1j*h)
    counts = []
    for j in range(2*n-1):
        transfer = u[2*j+2:2*j+4, 2*j:2*j+2]
        p = np.sum(abs(transfer @ inputs)**2, axis=0)
        counts.append(rng.binomial(read.DRAWS, p).tolist())
    lo, hi = assembled.infer(counts)["price"]
    e = np.linalg.eigvalsh(h)
    assert 0 < lo < e[2*n] < e[2*n+1] < hi < e[2*n+2]


def test_diagonal_and_closing_link():
    # Amplify the defects on a short guide to check both analytic controls.
    n, epsilon = 8, 1/64
    a = pi/16
    t = a*(np.eye(n)-2*np.eye(n, k=-1))
    m = np.linalg.svd(t, compute_uv=False)[-1]
    d = epsilon*np.eye(n)
    shifted = np.block([[d, t], [t.T, -d]])
    assert abs(np.linalg.eigvalsh(shifted)[n]-np.hypot(m, epsilon)) < 1e-14
    t[0, -1] = -epsilon
    bound = 1/(4/(3*abs(a*2**(1-n)-epsilon))+1/a)
    assert np.linalg.svd(t, compute_uv=False)[-1] >= bound > m


@pytest.mark.parametrize("row", [[0]*4, [1]*3, [read.DRAWS]*4, [-1]*4, [.3]*4])
def test_refuse_unresolved_counts(row):
    with pytest.raises(ValueError):
        assembled.infer([row]*15)
