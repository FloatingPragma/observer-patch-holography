"""Shared Klein-Gordon mean reconstruction on a supplied static three-sphere."""

import json
from math import sqrt, asin, pi, acos
import numpy as np
from sympy import GF
from sympy.polys.matrices import DomainMatrix
from .readings import measured, mean, energies


def kernel(z, degree):
    u, v = 1, 2 * z
    for _ in range(2, degree + 1):
        u, v = v, 2 * z * v - u
    return v


def geometry(adjacency):
    # Gram of the dodecahedral directions, read from graph distances.
    distance = np.full((20, 20), 30, dtype=int)
    for i in range(20):
        distance[i, list(adjacency[i])] = 1
    np.fill_diagonal(distance, 0)
    for k in range(20):
        distance = np.minimum(distance, distance[:, [k]] + distance[[k], :])
    assert distance.max() == 5
    D = np.array([3, sqrt(5), 1, -1, -sqrt(5), -3])[distance] / 3
    assert np.allclose(D @ D, (20 / 3) * D) and np.linalg.matrix_rank(D, tol=1e-9) == 3
    # X=(1, d)/sqrt(2). Verify exact rank after reduction Q(sqrt(5)) -> F_p
    # on the integral entries with denominators powers of 6.
    p = 1009
    root = next(x for x in range(p) if x * x % p == 5)
    # Exactly verify D²=(20/3)D in the basis 1, sqrt(5).
    a = np.array([3, 0, 1, -1, 0, -3])[distance]
    b = np.array([0, 1, 0, 0, -1, 0])[distance]
    assert np.array_equal(a @ a + 5 * b @ b, 20 * a)
    assert np.array_equal(a @ b + b @ a, 20 * b)
    W = (a.astype(object) + root * b) % p
    assert np.array_equal(((W @ W - 20 * W) % p), np.zeros((20, 20)))
    W = (W + 3) * pow(6, -1, p) % p
    mats = {}
    for ell in (4, 5):
        rank = DomainMatrix.from_list((kernel(W, ell) % p).tolist(), GF(p)).rank()
        assert rank == 20
        mats[ell] = kernel((1 + D) / 2, ell)
    return mats


def params(alias):
    w = np.array([asin(sqrt(r) / 3) + alias * 2 * pi for r in (1, 6)])
    rad = sqrt(11 / (w[1] ** 2 - w[0] ** 2))
    mu = sqrt(w[0] ** 2 - 24 / rad**2)
    assert np.allclose(w * w, mu**2 + np.array([24, 35]) / rad**2)
    return w, dict(
        alias=alias,
        radius=rad,
        mass=mu,
        neighbor_distance=rad * acos((1 + sqrt(5) / 3) / 2),
    )


def interpolate(mats, alias):
    omega, info = params(alias)
    t = np.arange(1, 9)
    cols = np.array(
        [
            np.where(t % 2, np.sin(w * t), 0)
            if odd
            else np.where(t % 2, 0, np.cos(w * t))
            for odd in (False, True)
            for w in omega
        ]
    ).T
    # The primary decoder uses four non-overlapping time slots per listener.
    solve = np.linalg.inv(cols[:4])

    def construct(first):
        assert first.shape == (4, 20)
        amps = solve @ first
        coefs = np.array(
            [np.linalg.solve(mats[4 + (i % 2)], x) for i, x in enumerate(amps)]
        )
        sampled = np.array([mats[4 + (i % 2)] @ x for i, x in enumerate(coefs)])
        y = cols @ sampled
        return y, coefs

    return construct, info


def audit():
    results = {}
    for key, _, data in measured():
        mats = geometry([row[0] for row in data])
        # Confirm that these same measured signs have the required two bands.
        A = np.zeros((20, 20), dtype=int)
        for i, (nbr, signs, *_) in enumerate(data):
            A[i, list(nbr)] = signs
        eye = np.eye(20, dtype=int)
        assert np.array_equal(A, -A.T)
        assert not np.any((A @ A + eye) @ (A @ A + 6 * eye))
        z = [[mean(row) for row in rx[1:]] for _, _, rx, _, _ in data]
        first = np.array([a[:4] for a in z], float).T
        readings = np.array(z, float).T
        models = []
        for alias in (1, 2):
            reconstruct, info = interpolate(mats, alias)
            pred, _ = reconstruct(first)
            error = float(np.max(abs(pred[4:] - readings[4:])))
            assert error < 1e-9
            for h in range(20):
                a = float(25 * sum(energies(pred[1::2, h].tolist())))
                b = 25 * sum(energies(z[h][1::2]))
                assert abs(a - float(b)) < 1e-6 and b.denominator == 1
            models.append(dict(**info, max_error=error))
        assert models[0]["radius"] != models[1]["radius"]
        results[key] = dict(models=models, later_means=int(readings[4:].size))
    return results


if __name__ == "__main__":
    assert __debug__
    print(json.dumps(audit(), indent=2))
