"""Independent modular checks by determinants and fixed points of Frobenius."""

import json
from pathlib import Path
import numpy as np
from ...row_04.quantum_flight import launch

HERE = Path(__file__).resolve().parent


def determinant(M, p):
    A = M.copy() % p
    d = 1
    for j in range(len(A)):
        rows = np.flatnonzero(A[j:, j])
        if not len(rows):
            return 0
        i = j + rows[0]
        if i != j:
            d = -d
            A[[i, j]] = A[[j, i]]
        v = int(A[j, j])
        d = d * v % p
        A[j] = A[j] * pow(v, -1, p) % p
        A[j + 1 :] = (A[j + 1 :] - A[j + 1 :, j, None] * A[j]) % p
    return d


def trim(f):
    i = np.flatnonzero(f)
    return f[: i[-1] + 1] if len(i) else f[:0]


def mod(f, g, p):
    f = trim(f % p)
    inv = pow(int(g[-1]), -1, p)
    while len(f) >= len(g):
        f[-len(g) :] = (f[-len(g) :] - g * (int(f[-1]) * inv % p)) % p
        f = trim(f)
    return f


def fixed(f, p, checks):
    X = np.array([0, 1], dtype=np.int64)
    y = X
    answer = {}
    for n in range(1, max(checks) + 1):
        # Binary exponentiation for one further application of Frobenius.
        r = np.array([1], dtype=np.int64)
        for digit in bin(p)[2:]:
            r = mod(np.convolve(r, r), f, p)
            if digit == "1":
                r = mod(np.convolve(r, y), f, p)
        y = r
        if n in checks:
            v = np.zeros(52, dtype=np.int64)
            v[: len(r)] = r
            v[1] -= 1
            a, b = f, trim(v % p)
            while len(b):
                a, b = b, mod(a, b, p)
            answer[n] = len(a) - 1
    return answer


def verify(coefficients):
    f, _ = launch.complete()
    C = f.c.astype(np.int64)
    corners = np.rint(6 * f.area).astype(int)
    assert len(coefficients) == 53 and not any(map(int, coefficients[1::2]))
    for p, checks in [(293, {1: 0, 2: 2, 5: 0, 25: 50}), (331, {4: 0, 26: 0, 52: 52})]:
        v = np.array([int(a) % p for a in reversed(coefficients)])
        assert v[-1] and v[0]
        M = (C.T @ C) * np.array([6 * pow(int(z), -1, p) for z in corners])[None, :] % p
        T = (4 * M - (M @ M % p) * pow(9, -1, p)) % p
        assert determinant(T, p) == 0
        for x in range(1, 28):
            r = 0
            for a in v[::-2]:
                r = (r * x + int(a)) % p
            assert (
                r * x % p
                == int(v[-1]) * determinant(x * np.eye(27, dtype=np.int64) - T, p) % p
            )
        assert fixed(v, p, checks) == checks


if __name__ == "__main__":
    verify(json.loads((HERE / "spectrum.json").read_bytes())["coefficients"])
    print("Both reductions and all seven fixed-point counts passed.")
