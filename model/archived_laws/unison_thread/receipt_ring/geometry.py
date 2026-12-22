"""Exact integer identities for the two cycles in the endpoint model."""

import numpy as np


def verify():
    eye = np.eye(5, dtype=np.int64)
    mid = 5 * eye - np.ones_like(eye)  # five times the centering projector
    f = np.roll(eye, 1, axis=1)
    L = 2 * eye - f - f.T
    N = 2 * eye - f @ f - f.T @ f.T
    eq = np.testing.assert_array_equal

    # ||Lx+Ny||²/5 = x'Lx + y'Ny - ||P(x-y)||².
    eq(L + N, mid)
    eq(L @ N, mid)
    eq(N @ L, mid)
    eq(mid @ mid, 5 * mid)
    eq(L @ L, 5 * L - mid)
    eq(N @ N, 5 * N - mid)
    # 4L-N positive semidefinite implies 5L >= mid.
    eq(4 * L - N, L @ L)
    eq((eye + f).T @ (eye + f), 4 * eye - L)

    # phi² L - N = phi ((B + phi mid)/5)² with phi² = 1+phi.
    B = 5 * L - 3 * mid
    mixed = B @ mid + mid @ B
    eq(mixed + mid @ mid, 25 * (L - N))
    eq(B @ B + mixed + 2 * mid @ mid, 25 * L)


if __name__ == "__main__":
    verify()
