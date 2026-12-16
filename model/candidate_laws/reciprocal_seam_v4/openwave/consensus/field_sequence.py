"""An ordered interference prediction from sharp return probabilities."""

from pathlib import Path
import json
from math import pi, sqrt
import cmath

import numpy as np
from scipy.linalg import toeplitz
from scipy.special import roots_legendre

from . import screen_return as s

OUT = Path(__file__).with_suffix(".json")
GAIN = 0.5
LENGTHS = (8, 16, 32, 64, 128, 256, 384)
COPIES = (1, 4, 16, 64, 256, 1024)


def windows(t):
    f = np.exp(1 - 1 / (1 - t * t))
    df = -2 * t * f / (1 - t * t) ** 2
    return np.array([f, t * f]), np.array([df, f + t * df])


def smears(N):
    return sqrt(pi) * GAIN * windows(np.arange(1 - N, N) / N)[0]


def measured(N, returns):
    f = smears(N)
    table = toeplitz(returns[: 2 * N - 1])
    return f @ table @ f.T


def target(n):
    """Continuum quadrature independent of the sweep response."""
    t, w = roots_legendre(n)
    b, db = windows(t)
    gram = np.zeros((2, 2), complex)
    for i in range(2):
        for j in range(2):

            def difference(k):
                x = b[k]
                y = t[:, None] - t[None, :]
                z = (x[:, None] - x[None, :]) / np.where(y == 0, 1, y)
                np.fill_diagonal(z, db[k])
                return z

            inner = w @ (difference(i) * difference(j)) @ w / 2
            outer = (b[i] * b[j] * 2 / (1 - t * t)) @ w
            gram[i, j] = inner + outer + 1j * pi * ((b[i] * db[j]) @ w)
    return gram * GAIN**2


def gaussian(c):
    return cmath.exp(-np.trace(c) / 2 - c[0, 1])


def kick(c, M):
    """Single-pair rank-two rotations with independent copies of equal weight."""
    a, b = map(sqrt, np.diag(c).real)
    ca, cb = np.cos(np.array([a, b]) / sqrt(M))
    sa, sb = np.sin(np.array([a, b]) / sqrt(M))
    return (ca * cb - sa * sb * c[0, 1] / (a * b)) ** M


def bound(c, M):
    return sum(np.sqrt(np.diag(c).real)) ** 4 / (6 * M)


def quadratures(z):
    return [(1 + float(t)) / 2 for t in (z.real, z.imag)]


def describe(c):
    return dict(
        variance=np.diag(c).real.tolist(),
        ordered=[float(c[0, 1].real), float(c[0, 1].imag)],
        gaussian=quadratures(gaussian(c)),
        adaptive=script(c),
    )


def script(c, M=None):
    """Probability tree for one f probe, with the next probe chosen by its reply."""
    # A blank plus the span of the two returned vectors gives the local action.
    from scipy.linalg import expm

    v = np.linalg.cholesky(c).conj().T
    probes = ((1, 0), (0, 1), (1, 1))
    table = {}
    for x, y in probes:
        a = np.zeros((3, 3), complex)
        a[1:, 0] = v @ np.array([x, y])
        a[0, 1:] = a[1:, 0].conj()
        if M:
            table[x, y] = expm(1j * a / sqrt(M))
            table[-x, -y] = table[x, y].conj().T

    def expectation(word):
        if not word:
            return 1
        if M:
            u = np.eye(3, dtype=complex)
            for k in word:
                u = u @ table[k]
            return u[0, 0] ** M
        gram = np.array(word) @ c @ np.array(word).T
        return cmath.exp(-np.trace(gram) / 2 - np.triu(gram, 1).sum())

    joint = []
    for first in (1, -1):
        later = probes[1 if first == 1 else 2]
        for second in (1, -1):
            # (I−i second U_later)(I+first U_f)/4 in action order.
            paths = [
                (1, ()),
                (first, (probes[0],)),
                (-1j * second, (later,)),
                (-1j * first * second, (later, probes[0])),
            ]
            p = 0j
            for a, pre in paths:
                adj = tuple((-x, -y) for x, y in reversed(pre))
                for b, post in paths:
                    p += np.conj(a) * b * expectation(adj + post) / 16
            assert abs(p.imag) < 1e-10 and 0 < p.real < 1
            joint.append(float(p.real))
    assert abs(sum(joint) - 1) < 1e-10
    return joint


def report():
    w = s.ordered(s.apparatus())
    cont = target(256)
    rows = []
    for N in LENGTHS:
        c = measured(N, w)
        rows.append(
            dict(
                N=N,
                **describe(c),
                comparisons=[
                    dict(
                        copies=M,
                        adaptive=script(c, M),
                        probabilities=quadratures(kick(c, M)),
                        error_at_fixed_covariance=abs(gaussian(c) - kick(c, M)),
                        bound=bound(c, M),
                        error_to_limit=abs(gaussian(cont) - kick(c, M)),
                    )
                    for M in COPIES
                ],
            )
        )
    return dict(gain=GAIN, continuum=describe(cont), panels=rows)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
