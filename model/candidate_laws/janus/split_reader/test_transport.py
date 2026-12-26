"""Predict Janus v1 pooled first appearances from four consecutive readings."""

import numpy as np
from numpy.testing import assert_array_equal as equal

from .. import law
from ..fields.readings import decode
from .test_band import check_band, cut_band


def predict(first, A, U):
    """Extend integer group totals at collections 0 through 3 to all twelve."""
    h0, h1, h2, h3 = first
    I, J = np.eye(12, dtype=int), np.ones_like(A)
    h4 = (6*I - 6*U + 2*J) @ h0 + (-3*I + 3*A + 3*U - J) @ h1
    h5 = ((-9*I + 15*A + 21*U - 7*J) @ h0 + (6*I - 6*A - 12*U + 2*J) @ h1
          + (-3*I + 3*A + 3*U) @ h2 - 3*h3)
    equal(h4 % 3, 0)
    equal(h5 % 3, 0)
    half = [h0, h1, h2, h3, h4 // 3, h5 // 3]
    return np.stack(half + [U @ h for h in reversed(half)])


def check_memories(H, A, D):
    """On the leading triplet A acts by √5 and D by 2. The first three
    maps yield three orthogonal triplets with positive squared norms.
    All later maps lie in their span, so the common spatial span has
    dimension nine. This counts neither clock ticks nor delay registers.
    """
    # Keep both odd triplets. Right multiplication by A implements ±√5
    # exactly, and scaling the residual by five keeps every entry integral.
    Y = H.transpose(0, 2, 1) @ D
    I = np.eye(12, dtype=int)
    V = Y[0]
    W = Y[1] - 2*V
    R5 = 5*Y[2] - 10*W - V @ (10*I + 2*A)
    equal(V.T @ W, 0)
    equal(V.T @ R5, 0)
    equal(W.T @ R5, 0)
    equal(V.T @ V, 10*D)
    equal(W.T @ W, 2*D @ (5*I + 2*A))
    equal(R5.T @ R5, 50*D @ (6*I + 2*A))
    equal(10*Y[3], 12*V @ A + 20*W + R5 @ (I + A))
    equal(Y[4], 2*V @ A + W @ (A - 2*I))
    equal(10*Y[5], 10*V @ A + R5 @ (A - 5*I))
    equal(Y[::-1], -Y)


def test_signed_transport():
    _, logs, _, _ = law.run(1, law.opening(80, 2012), order=2)
    book = logs[0][-1]
    names = list(book)
    X, A, U, C, S = cut_band(decode(list(book.values())))
    D, _ = check_band(A, U, C, S)

    # Use actual new seals in each journal, including the listener's own
    # at zero. Count an author once even when later collections retain it.
    shells = np.zeros((12, len(names), len(names)), dtype=int)
    for i, home in enumerate(names):
        seen = set()
        for r, collection in enumerate(logs[home]):
            for author in collection.keys() - seen:
                assert collection[author] == book[author]
                shells[r, i, names.index(author)] = 1
            seen.update(collection)
        assert seen == book.keys()
    H = X.T @ shells
    equal(predict(H[:4], A, U), H)
    check_memories(H, A, D)

    # Score the actual three signed verdicts per author. The two mixtures
    # below select seals, without changing the law or the journal entries.
    signs = np.array([[page.w for page in own] for own, _ in book.values()])
    equal(predict(H[:4] @ signs, A, U), H @ signs)
    left = H[:, :, [names.index(j) for j in (0, 6)]].sum(axis=2)
    right = H[:, :, [names.index(j) for j in (1, 4)]].sum(axis=2)
    equal(left[:3], right[:3])
    assert np.abs(left[3] - right[3]).sum() == 4
