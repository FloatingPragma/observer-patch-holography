"""Check a doublet by time reversal, column residuals and the negative index."""

import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import eigsh, splu


def partner(v):
    a, b = np.split(v, 2)
    return np.concatenate((-b.conj(), a.conj()))


def solve(h):
    n = h.shape[0]//2
    values, states = eigsh(h, k=2, which="SA", v0=np.r_[np.ones(n), np.zeros(n)], tol=1e-11)
    first = states[:, values.argmin()]
    pair = np.column_stack((first, partner(first)))
    np.testing.assert_allclose(pair.conj().T @ pair, np.eye(2), atol=1e-12, rtol=0)
    column = h @ pair
    price = float(np.vdot(first, column[:, 0]).real)
    residual = float(np.linalg.norm(column-price*pair))
    if not residual < 1e-10:
        raise ValueError("Unresolved stationary pair")
    return pair, price, residual


def index(h, cut):
    """Treat the numerical factors as proposals. Multiply back with real diagonal."""
    shifted = (h-cut*eye(h.shape[0])).tocsc()
    lu = splu(shifted, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0,
              options=dict(SymmetricMode=True, Equil=False))
    if not np.array_equal(lu.perm_r, lu.perm_c):
        raise ValueError("Unmatched permutations")
    d = lu.U.diagonal().real
    order = np.argsort(lu.perm_r)
    lower = lu.L.tocsr()
    upper = lower.conj().T.tocsr()
    del lu
    target = shifted.tocsr()[order, :][:, order]
    ones = np.ones(len(d))
    budget = float(np.max(abs(lower) @ (abs(d)*(abs(upper) @ ones))))
    worst = 0.
    for i in range(0, len(d), 128):
        part = slice(i, i+128)
        block = lower[part].multiply(d).tocsr()
        residual = block @ upper-target[part]
        error = float(np.max(abs(residual) @ ones))
        if not np.isfinite(error):
            raise ValueError("Nonfinite residual")
        worst = max(worst, error)
    return dict(cut=cut, negative=int(np.sum(d < 0)), budget=budget, error=worst)
