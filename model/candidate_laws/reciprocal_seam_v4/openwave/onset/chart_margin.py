"""Error margin from all eighteen product replies on one ordered colour pair."""

from math import sqrt

import numpy as np

GAP = 1 - 1 / sqrt(3)
IX = [
    (i, j) for i, j in np.ndindex(9, 9) if sorted(divmod(i, 3)) == sorted(divmod(j, 3))
]


def spectrum():
    """Return 81 times the squared principal cosines and their multiplicities."""
    # Entries of the overlap of the two allowed operator bases are omega**e/9.
    e = np.array(
        [
            [
                np.dot(divmod(i, 3), divmod(k, 3)) - np.dot(divmod(j, 3), divmod(m, 3))
                for k, m in IX
            ]
            for i, j in IX
        ]
    )
    residues = (e[:, None, :] - e[None, :, :]) % 3
    zero, one, two = [(residues == s).sum(axis=-1) for s in range(3)]
    assert np.array_equal(one, two)
    d = zero - one
    eye = np.eye(15, dtype=int)
    roots = [0, 9, 27, 81]
    # Clear the denominators in the four spectral projections.
    result = {}
    for r in roots:
        a, scale = eye, 1
        for k in roots:
            if k != r:
                a = a @ (d - k * eye)
                scale *= r - k
        assert not np.any((d - r * eye) @ a)
        assert np.trace(a) % scale == 0
        result[r] = int(np.trace(a) // scale)
    # The diagonal chirality gives a Hermitian sharpness direction.
    x = np.array([(0, 1, -1)[(i % 3 - i // 3) % 3] if i == j else 0 for i, j in IX])
    assert np.array_equal(d @ x, 27 * x)
    return result


def bounds(epsilon, contacts):
    """Worst private failure and deviation of any effect on normalized outputs."""
    if not 0 <= epsilon <= 1 or contacts < 0:
        raise ValueError("Need a probability and a nonnegative contact count")
    leakage = 18 * epsilon / GAP
    failure = min(1.0, contacts**2 * leakage)
    if leakage >= 3:
        return failure, float(bool(contacts))
    delta = sqrt(2 * leakage / (1 + sqrt(1 - leakage / 3)))
    return failure, min(1.0, contacts * delta)


if __name__ == "__main__":
    print("Squared cosines x81, multiplicities", spectrum())
    for eps, n in [(1e-4, 1), (1e-6, 15), (1e-8, 150)]:
        print(eps, n, bounds(eps, n))
