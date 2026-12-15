"""A finite comparison for locating the first causal opportunity from terminal reads."""

from flint import fmpz_mat
import numpy as np

from .test_five_clock import FIRST, SWAPS, VISITS, reorder, transfer

COEFF = (8, -10, -9, 27, -11)


def positive(a):
    """All eigenvalues positive by the signs of det(xI + A)."""
    assert np.array_equal(a, a.conj().T)
    r = np.block([[a.real, -a.imag], [a.imag, a.real]])
    assert np.array_equal(r, r.astype(np.int64))
    assert all(c > 0 for c in fmpz_mat((-r).astype(np.int64).tolist()).charpoly())


def test_common_prefix():
    for site, starts in FIRST.items():
        for j, n in enumerate(starts):
            word = (VISITS * 10)[j:]
            k = word.index(3 if site == 4 else 0)
            for r in range(1, 6):
                actual = word[k : n + 4 * (r - 1)]
                if site == 4:
                    assert actual == (3, 2, 1, 0) * r
                else:
                    reorder(actual, (3, 2, 3) + (0, 1, 2, 3) * r + (0, 1, 0))


def test_signs():
    # In common units 12*2^20. Each entry of an unscaled W is bounded
    # by 3*sqrt(2^n) from unitarity. Exact binary integers at every step.
    scale = 12 * 2**20
    assert 1000 * sum(map(abs, COEFF)) * (81 * 18 + 1) * 2**20 + 117 * scale < 2**53
    b = []
    for n in range(4, 21, 4):
        w = transfer(n).trace(axis1=0, axis2=3)
        b.append((w.conj().T @ w - 2**n * np.eye(81)) * 2 ** (20 - n))
    early = sum(c * t for c, t in zip(COEFF, b, strict=True))
    late = sum(c * t for c, t in zip(COEFF[1:], b[:4], strict=True))
    positive(-1000 * early - 117 * scale * np.eye(81))
    positive(1000 * late - 117 * scale * np.eye(81))


def test_reset_at_prepared_cut():
    # Partial trace over the uniform starting receiver, separately for
    # both physical orders. Denominator 36*2^19.
    assert 1000 * 3 * (81 * 18 + 1) * 2**19 < 2**53
    for site, n in ((4, 6), (0, 11)):
        u = np.eye(243)
        b = []
        for t in range(1, n + 9):
            u = u + 1j * u[SWAPS[VISITS[(t - 1) % 4]]]
            if t < n or (t - n) % 4:
                continue
            a = (
                u.reshape(3, 81, 81, 3)
                if site == 4
                else u.reshape(81, 3, 3, 81).transpose(1, 0, 3, 2)
            )
            w = a.trace(axis1=0, axis2=3)
            c = w.conj().T @ w - 2**t * np.eye(81)
            reduced = (
                c.reshape(3, 27, 3, 27).trace(axis1=0, axis2=2)
                if site == 4
                else c.reshape(27, 3, 27, 3).trace(axis1=1, axis2=3)
            )
            b.append(reduced * 2 ** (19 - t))
        x, y, z = b
        unit = 36 * 2**19 * np.eye(27)
        positive(10 * (41 * y - 100 * x) - unit)
        positive(10 * (100 * y - 41 * z) - unit)
