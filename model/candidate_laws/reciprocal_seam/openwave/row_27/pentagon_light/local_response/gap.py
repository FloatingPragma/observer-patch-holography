"""Rational lower-bound certificate for the nonzero frequencies."""

from collections import defaultdict
from fractions import Fraction as Q
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from ..atlas import require


def verify(chart):
    """A floating factorization proposes a proof. Only integer comparisons
    check the sign count, the residual and the inverse matrix bound."""
    gram = chart.C.T @ chart.C
    T = 600 * gram.astype(np.int64) - diags(chart.area6, 0, dtype=np.int64)
    proposal = splu(
        T.astype(float).tocsc() / 600.0,
        permc_spec="MMD_AT_PLUS_A",
        diag_pivot_thresh=0,
        options=dict(SymmetricMode=True),
    )
    order = np.argsort(proposal.perm_c)
    require(np.array_equal(np.sort(order), np.arange(chart.F)), "Permutation")
    scale = 1 << 36
    D = list(map(int, np.rint(scale * proposal.U.diagonal())))
    lower = proposal.L.tocsc()
    store = defaultdict(int)
    target = T.tocsr()[order, :][:, order].tocoo()
    for i, j, v in zip(target.row, target.col, target.data, strict=True):
        if i >= j:
            store[int(i), int(j)] = -int(v) * scale**3
    cols = []
    for k in range(chart.F):
        span = slice(lower.indptr[k], lower.indptr[k + 1])
        col = sorted(
            (int(i), int(round(w * scale)))
            for i, w in zip(lower.indices[span], lower.data[span], strict=True)
        )
        require(col[0] == (k, scale), "Unit lower triangular")
        cols.append(col[1:])
        for i, a in col:
            for j, b in col:
                if j > i:
                    break
                store[i, j] += 600 * D[k] * a * b
    sums = [0] * chart.F
    for (i, j), value in store.items():
        sums[i] += abs(value)
        if i != j:
            sums[j] += abs(value)
    residual = Q(max(sums), 600 * scale**3)
    # Unit lower and upper triangular substitution with absolute values
    # and outward rounding to an integer over the chosen scale.
    left = [scale] * chart.F
    right = [scale] * chart.F
    for j, c in enumerate(cols):
        for i, v in c:
            left[i] += (abs(v) * left[j] + scale - 1) // scale
    for j in reversed(range(chart.F)):
        for i, v in cols[j]:
            right[j] += (abs(v) * right[i] + scale - 1) // scale
    inv = Q(max(left) * max(right), scale * min(map(abs, D)))
    require(sum(x < 0 for x in D) == 1 and residual * inv < 1, "Inertia check failed")
    return dict(
        scale=scale,
        negative_pivots=1,
        residual_infinity=str(residual),
        inverse_infinity_bound=str(inv),
        product=float(f"{float(residual * inv):.4g}"),
        floor="1/100",
    )
