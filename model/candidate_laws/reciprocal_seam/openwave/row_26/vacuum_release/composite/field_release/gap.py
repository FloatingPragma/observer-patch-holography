"""Exact static-detuning certificate from rounded candidate potentials."""

from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu
import numpy as np

from ..sample import Survey
from .motion import preparation


def gap():
    s = Survey(4)
    _, _, keys, signs = preparation(s)
    a, b = np.array(s.full.seams).T
    A = csr_matrix((np.ones(len(a), dtype=np.int64), (a, b)), shape=(len(s.g),) * 2)
    L = -A - A.T
    L.setdiag(3)
    # Only the two remote probes are needed.
    edges = np.r_[0:6, 42:114]
    p = np.array(keys)[edges]
    B = np.zeros((len(s.g), len(p)), dtype=np.int64)
    B[a[p], np.arange(len(p))] = signs[edges]
    B[b[p], np.arange(len(p))] = -signs[edges]
    factor = splu(L[1:, 1:].tocsc().astype(float))
    scale = 2**46
    y = factor.solve(B[1:].astype(float))
    assert np.all(np.abs(y) < 2)
    z = np.zeros_like(B)
    z[1:] = np.rint(y * scale).astype(np.int64)
    residual = scale * B - L @ z
    assert np.max(abs(residual)) < 32
    err = int(abs(residual).sum(axis=0).max())
    T = B.T @ z
    d = np.diag(T)
    assert np.all(d > err)
    lower = []
    for start in range(6, len(p), 6):
        # Source occupied exit u, with either a probe exit v or bare.
        # Compare to all probe exits w or bare with source unshifted.
        v = slice(start, start + 6)
        probe = np.r_[0, d[v]]
        both = d[:6, None] + probe[None, :]
        both[:, 1:] += 2 * T[:6, v]
        diff = both[:, :, None] - probe[None, None, :]
        lower.append(int(np.min(abs(diff))) - 5 * err)
    # The products fit int64 even under the loose bound on z.
    assert 4000 * min(lower) > scale
    return dict(
        scale=scale,
        max_residual=err,
        gap_numerators=lower,
        lower_bound=min(lower) / scale,
    )


if __name__ == "__main__":
    print(gap())
