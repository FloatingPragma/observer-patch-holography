"""Direct and dual comparators for an Aperture signal."""

import numpy as np
from scipy.linalg import expm


def pair(A):
    a = A[:, 0]
    b = 1j * A[::-1, 1]
    return np.stack((a, b, a, b)).astype(complex)


def turn(p, T=None):
    if T is None:
        p[:] = p[:, ::-1].copy()
    else:
        p[:] = p @ T.T


def run(p, A, t, d, gain, check):
    # Local matrix of the two directed flows.
    v = A / np.linalg.norm(A, axis=1)[:, None]
    flows = np.sqrt(np.maximum(0.0, [t + d, t - d]))[:, None] * v
    block = flows @ flows.conj().T
    # Half of the incoming *amplitude* gain. The two comparators
    # see reciprocal factors. All controls travel together.
    r = np.sqrt(gain)
    kick = np.array([r, 1 / r])
    for n in (0, 2):
        K = block if n == 0 else np.diag(block.diagonal())
        X = np.zeros((4, 4), complex)
        X[:2, 2:] = K
        X[2:, :2] = K - K.trace() * np.eye(2)
        y = (p[n : n + 2] * kick).ravel()
        if check:
            w = y
            for k in range(24, 0, -1):
                w = y + (X @ w) / k
        else:
            w = expm(X) @ y
        p[n : n + 2] = w.reshape(2, 2) * kick


def read(p, A):
    a = A[:, 0]
    s = p[::2]
    # Balanced comparisons against the carried reference column
    z = 2 * (s @ a.conj()) / (np.vdot(a, a).real + np.sum(abs(s) ** 2, axis=1))
    return z.view(float)
