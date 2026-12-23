"""Independent comparison of direct return probabilities and their trace representation."""

from itertools import product
from math import sqrt

import numpy as np

from .frames import R, opposite, ports
from .law import vertices


def check(m):
    if m not in (5, 6):
        raise ValueError("The third addition completes a five- or six-contact corner")
    # Directions at the two ends of the four consecutive recorded words.
    pairs = list(product(ports, repeat=2))
    ends = np.array(pairs)
    t = np.array(
        [
            [
                1
                if i == j
                else -1
                if j == opposite[i]
                else (1 if j in R[i] else -1) / sqrt(5)
                for j in ports
            ]
            for i in ports
        ]
    )
    x, y = np.array([(i, i) for i in ports] if m == 5 else pairs).T
    weights = np.ones(len(x)) if m == 5 else 1 + t[x, y]
    # Only the edges in the new gap survive conditioning on the older four words.
    direct = weights * (1 + t[ends[:, 0], :][:, x]) * (1 + t[ends[:, 1], :][:, y])
    direct /= direct.sum(axis=1, keepdims=True)
    assert np.all(direct >= 0) and np.allclose(direct.sum(axis=1), 1)

    # The following matrices are calculated after the probability table.
    directions = np.array(vertices, dtype=float)
    directions[abs(directions) == 2] *= (1 + sqrt(5)) / 4
    directions /= np.linalg.norm(directions, axis=1, keepdims=True)
    assert np.max(abs(directions @ directions.T - t)) < 1e-14
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    p = (np.eye(2) + np.einsum("ai,ijk->ajk", directions, pauli)) / 2
    incoming = np.array([np.kron(p[i], p[j]) for i, j in pairs])
    atoms = np.array(
        [w * np.kron(p[i], p[j]) for w, i, j in zip(weights, x, y, strict=True)]
    )
    eigen, basis = np.linalg.eigh(atoms.sum(0))
    live = eigen > 1e-10
    basis = basis[:, live]
    d = len(eigen[live])
    assert d == m - 2
    weighted = basis * np.sqrt(eigen[live])
    dual = basis / np.sqrt(eigen[live])
    states = weighted.conj().T @ incoming @ weighted
    states /= np.trace(states, axis1=1, axis2=2)[:, None, None]
    effects = dual.conj().T @ atoms @ dual
    assert np.max(abs(effects.sum(0) - np.eye(d))) < 1e-13
    for a in (states, effects):
        assert np.max(abs(a - a.conj().transpose(0, 2, 1))) < 1e-13
        assert np.linalg.eigvalsh(a).min() > -1e-13
    represented = np.einsum("ijk,lkj->il", states, effects)
    error = float(np.max(abs(represented - direct)))
    assert error < 1e-13
    assert np.linalg.matrix_rank(direct, tol=1e-10) == d * d
    result = dict(
        contacts=m,
        dimension=d,
        rank=d * d,
        entries=direct.size,
        positive=int((weights > 0).sum()),
        max_error=error,
    )
    if m == 5:
        a, b = [pairs.index(k) for k in ((0, 0), (0, opposite[0]))]
        assert abs(np.trace(states[a] @ states[b])) < 1e-13
        risk = float(np.minimum(direct[a], direct[b]).sum() / 2)
        assert abs(risk - (7 - sqrt(5)) / 16) < 1e-13
        result["minimum_error"] = risk
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to verify the representation")
    for size in (5, 6):
        print(check(size))
