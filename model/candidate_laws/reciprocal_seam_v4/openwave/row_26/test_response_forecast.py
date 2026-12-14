"""Blind long-lag check from the integer frequency bound and 296 short records."""

import numpy as np
from . import spectrum_bound, test_response_rank as a

P = a.P


def power(m, n):
    z = np.eye(len(m), dtype=np.int64)
    while n:
        if n % 2:
            z = (z @ m) % P
        m = m @ m % P
        n //= 2
    return z


def direct(n):
    # Two conjugate traces. Repeated squaring never needs a common time origin.
    total = np.zeros((3, 3), dtype=np.int64)
    for mult, axes, orders in a.sectors():
        m = len(axes)
        x = np.eye(m, dtype=np.int64)
        for order in orders:
            x = ((1 - a.ROOT) * x + (1 + a.ROOT) * x[order]) % P * pow(2, -1, P) % P
        # Conjugate sweep is the transpose of the inverse, not the inverse.
        y = np.eye(m, dtype=np.int64)
        for order in orders:
            y = ((1 + a.ROOT) * y + (1 - a.ROOT) * y[order]) % P * pow(2, -1, P) % P
        assert np.array_equal(y.T @ x % P, np.eye(m, dtype=np.int64))
        prob = power(x, n) * power(y, n) % P
        for v in axes.transpose(1, 0, 2):
            t = v.T @ prob @ v
            total += mult * (t + t.T)
    return (total % P) * pow(24 * 729, -1, P) % P


def relation():
    # z^d P(1024(z + 1/z)), as ascending powers of z.
    z = np.array([1], dtype=np.int64)
    coeffs = spectrum_bound.upper()[2].all_coeffs()
    for c in coeffs[1:]:
        z = np.convolve(z, [1024, 0, 1024]) % P
        z[len(z) // 2] = (z[len(z) // 2] + int(c % P)) % P
    assert np.array_equal(z, z[::-1]) and len(z) == 593
    return z * pow(int(z[0]), -1, P) % P


def continue_to(seed, relation, n):
    # Starting 592 indices are -295,...,+296, with lag 296 predicted
    # by the even relation centred at zero.
    d = len(seed)
    centre = np.tensordot(relation[d:-1], seed, axes=(0, 0)) * 2 - relation[d] * seed[0]
    last = (-centre * pow(2, -1, P)) % P
    data = np.concatenate((seed[:0:-1], seed, last[None]))
    q = np.zeros(2 * d, dtype=np.int64)
    q[0] = 1
    for bit in bin(n + d - 1)[2:]:
        u = np.convolve(q, q) % P
        if bit == "1":
            u = np.insert(u, 0, 0)
        for j in range(len(u) - 1, 2 * d - 1, -1):
            u[j - 2 * d : j + 1] -= (u[j] % P) * relation
        q = u[: 2 * d] % P
    return np.tensordot(q, data, axes=(0, 0)) % P


def test_far_comparison():
    seed = a.modular(296)
    rule = relation()
    for n in (296, 590, 6976, 1000000):
        expected = continue_to(seed, rule, n)
        assert np.array_equal(expected, direct(n))
        print(n, expected[0])
