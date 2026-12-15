"""Forward six-holder contrast, with the complete end match effect on fresh copies."""

import numpy as np

from . import exterior_balance as end, steady_window as window

PAIRS = (((0, 5), (1, 4), (2, 3)), ((0, 4), (1, 5), (2, 3)), ((0, 1), (2, 3), (4, 5)))


def stock(ids):
    # One sector of fixed colour counts. Keep coherences of all its arrangements.
    eye = np.eye(len(ids))

    def swap(i, j):
        perm = np.arange(729).reshape((3,) * 6).swapaxes(i, j).ravel()[ids]
        assert np.array_equal(np.sort(perm), ids)
        return eye[np.searchsorted(ids, perm)]

    changes = []
    for links in PAIRS:
        x = eye
        for i, j in links:
            x = (3 * swap(i, j) - eye) @ x
        changes.append(x)
    p = [(eye - swap(j, j + 1)) / 2 for j in range(5)]
    t = [eye - (1 + 1j) * a for a in p]
    q = sum(p[j] / 2 + t[j].conj().T @ p[2] @ t[j] for j in (1, 3))
    return np.array(changes, complex), t[1] @ t[3], t[0] @ t[2] @ t[4], q


def test_first_and_steady_match_flags():
    left, middle, right = end.detector()
    # 1:4:1 question lottery, both end mismatches with probability 1/9.
    match = np.kron(np.eye(3), np.kron((left + 4 * middle + right) / 54, np.eye(3)))
    words = np.indices((3,) * 6).reshape(6, -1)
    counts = (words[:, None] == np.arange(3)[None, :, None]).sum(0).T
    first = np.zeros((3, 3), complex)
    flags = np.zeros((120, 3), complex)
    trace = np.zeros(3, complex)
    for pop in np.unique(counts, axis=0):
        ids = np.flatnonzero((counts == pop).all(1))
        x, a, b, q = stock(ids)
        trace += np.trace(x, axis1=1, axis2=2)
        op = match[np.ix_(ids, ids)]
        for n in range(len(flags)):
            # Direct local cross-check. Before division by 729, all operations
            # through two sweeps are small Gaussian dyadics, exact in complex128.
            if n < len(first):
                first[n] += np.einsum("ij,kji->k", q, x)
            x = a @ x @ a.conj().T
            flags[n] += np.einsum("ij,kji->k", op, x)
            # Continue a fresh unprobed copy, with no end replacements.
            x = b @ x @ b.conj().T

    assert not np.any(trace)
    assert not np.any(first[:2])
    np.testing.assert_array_equal(48 * first[2], 729 * np.array([-22, 26, -9]))
    np.testing.assert_allclose(-432 * flags[:3], first, rtol=0, atol=1e-9)

    poly = window.windows()[2]
    weights = np.array([int(c) / int(poly(1)) for c in poly])
    assert min(weights) > 0 and abs(weights.sum() - 1) < 1e-14
    pooled = weights @ flags / 729
    np.testing.assert_allclose(
        -432 * pooled,
        [-0.16925496398199, 0.16509463724635, 0.00761039375274],
        rtol=0,
        atol=5e-13,
    )
