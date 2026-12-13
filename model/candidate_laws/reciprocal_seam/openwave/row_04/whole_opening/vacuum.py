"""Bounded Gaussian response of a displaced blank, with exact integer enclosures."""

from math import isqrt, factorial
from fractions import Fraction as Q
import numpy as np
from ..terminal_line.bound import WEIGHTS, STEP, powers, S, upper_root, lower_root

K = 40
N = 192


def entry(n, m):
    if (n + m) % 2:
        return 0
    j = (n + m) // 2
    c = Q(factorial(j * 2), 4**j * factorial(j))
    return (-1) ** (j + m) * lower_root(c * c / (2 * factorial(n) * factorial(m)))


def calculate():
    assert (S, STEP, len(WEIGHTS)) == (10**14, 5, 11)
    assert min(WEIGHTS) > 0 and sum(WEIGHTS) == 10**6
    w = [Q(x, 10**6) for x in WEIGHTS]
    R = powers(10 * N + 1)
    f = np.array([[entry(n, m) for m in range(N)] for n in range(K)], object)
    tail = 2 * sum(
        Q(abs(entry(n, m)) + 1, S) ** 2 for m in (N, N + 1) for n in range(K)
    )
    assert tail < Q(1, 10**19)
    off = 0
    cross = []
    for j in range(1, len(w)):
        kept = 0
        for axis in (0, 1):
            v = np.array([R[j * m][axis] for m in range(N)], object)
            M = (f * v) @ f.T
            err = 3 * N * S**2 + S**3 // 10**19
            kept += sum(max(0, abs(x) - err) ** 2 for x in M.flat)
        top = Q(S, 4 * abs(R[j][1]))
        norm = upper_root(top - Q(kept, S**6))
        cross.append(str(norm))
        off += 2 * norm * sum(x * y for x, y in zip(w, w[j:]))
    high = upper_root(max(w) ** 2 + 4 * off) / 2 + max(w) / 2
    scalars = []
    for k in range(N):
        p = [sum(WEIGHTS[j] * R[j * k][i] for j in range(11)) for i in (0, 1)]
        scalars.append(isqrt(sum(x**2 for x in p)) // 10**6 + 3)
    A = np.array(
        [
            [(abs(f[n, m]) + 1) * scalars[abs(n - m)] for m in range(N)]
            for n in range(K)
        ],
        object,
    )
    leak = upper_root(Q(sum(x**2 for x in A[0, 1:]), S**4) + tail)

    block = A[1:, K:]
    mix = block @ block.T
    test = Q(36, 100)
    assert test > high
    row = max(
        Q(sum(a), S**2) + (Q(sum(b), S**4) + tail) / (test - high)
        for a, b in zip(A[1:, 1:K], mix)
    )
    assert row < test and leak < Q(29, 100000) and high < Q(15, 100)
    return dict(
        cross=cross,
        tail=str(tail),
        row=str(row),
        leak=str(leak),
        high=str(high),
        comp=str(test),
        weights=WEIGHTS,
        stride=STEP,
    )
