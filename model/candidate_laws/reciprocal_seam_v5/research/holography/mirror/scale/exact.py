"""Exact finite-field obstruction. No calibrated clock or branch is supplied."""

from itertools import product
from math import lcm

import numpy as np
from sympy import isprime, sqrt_mod

from . import readings as r
from .scale import PANELS


def scalar(x, p):
    return int(x.numerator) * pow(int(x.denominator), -1, p) % p


def tables(p):
    """Modular reduction of the complete recorded-primary comparison menu."""
    assert isprime(p) and 2**8 * p * p < 2**63
    i = int(sqrt_mod(-1, p))
    one = pow(2, -1, p)
    # Evaluate the two conjugate realisations of the neutral exchange independently.
    probes = np.zeros((32, 25), dtype=np.int64)
    denom = []
    altered = np.zeros_like(probes)
    for k, (a, b) in enumerate(product(r.ins.PROBES, repeat=2)):
        denom.append(
            pow(
                (1 + int(sum(abs(z) for z in a) == 2))
                * (1 + int(sum(abs(z) for z in b) == 2)),
                -1,
                p,
            )
        )
        for x, y in product(range(3), repeat=2):
            z = a[x] * b[y]
            u = (2, 1, 0)[x] + (8, 16, 0)[y]
            probes[u, k] = int(z.real)
            altered[u, k] = int(z.imag)
    W = [(probes + t * altered) % p for t in [i, -i]]
    U = [np.eye(32, dtype=np.int64) for t in W]
    rows = []
    for _ in range(12):
        for edge in r.ins.FIVE:
            perm = r.ins.route(5, *edge)
            for k, t in enumerate([i, -i]):
                U[k] = ((((1 - t) * U[k] + (1 + t) * U[k][perm]) % p) * one) % p
        assert np.array_equal(U[1].T @ U[0] % p, np.eye(32, dtype=np.int64))
        for loc in (1, 3):
            sign = np.array([1 if w & (1 << loc) else -1 for w in range(32)])
            rows.append(
                [U[1 - k].T @ (sign[:, None] * (U[k] @ W[k] % p)) % p for k in range(2)]
            )

    def inner(a, b):
        return ((a[0] * b[1] + a[1] * b[0]).sum(axis=0) % p) * one % p * denom % p

    outputs = np.array(
        [inner(W, m) for m in rows] + [inner(rows[a], rows[b]) for a, b in r.PAIRS]
    )
    result = []
    for l, t in r.HELD:
        weights = [scalar(k, p) for k in np.kron(r.phase.fresh(l), r.phase.fresh(t))]
        values = outputs @ np.array(weights) % p
        K = np.zeros((r.N, r.N), dtype=np.int64)
        for k, (a, b) in enumerate(r.PAIRS):
            K[a, b] = K[b, a] = (values[k + r.N] - values[a] * values[b]) % p
        result.append(K)
    return result


def determinant(A, p):
    B = A.copy()
    out = 1
    for c in range(len(B)):
        k = next((j for j in range(c, len(B)) if B[j, c]), None)
        if k is None:
            return 0
        if k != c:
            B[[c, k]] = B[[k, c]]
            out = -out
        v = int(B[c, c])
        out = out * v % p
        row = B[c] * pow(v, -1, p) % p
        B[c + 1 :] = (B[c + 1 :] - B[c + 1 :, c, None] * row[None, :]) % p
    return out


def raw():
    """Compute signed rational covariances. Keep the denominator per event."""
    words = list(product(range(5), repeat=2))
    X = np.zeros((32, 25), dtype=object)
    Y = np.zeros_like(X)
    denom = []
    for k, (i, j) in enumerate(words):
        a, b = r.ins.PROBES[i], r.ins.PROBES[j]
        denom.append(1 << ((i >= 3) + (j >= 3)))
        for p, q in product(range(3), repeat=2):
            u = (2, 1, 0)[p] + (8, 16, 0)[q]
            v = a[p] * b[q]
            X[u, k] = int(v.real)
            Y[u, k] = int(v.imag)
    U = np.eye(32, dtype=object)
    V = np.zeros_like(U)
    hist = [(X, Y)]
    for _ in range(12):
        for edge in r.ins.FIVE:
            U, V = r.ins.visit(U, V, r.ins.route(5, *edge))
        A = U @ X - V @ Y
        B = V @ X + U @ Y
        for j in (1, 3):
            signs = np.array([1 if w & (1 << j) else -1 for w in range(32)])[:, None]
            M, N = signs * A, signs * B
            hist.append((U.T @ M + V.T @ N, U.T @ N - V.T @ M))
    # Real parts of inner products of the pulled-back binary signs on each probe.
    gram = np.stack(
        [np.stack([(x * u + y * v).sum(axis=0) for u, v in hist]) for x, y in hist]
    )
    full = []
    for l, t in r.HELD:
        w = [
            r.ins.F(a, b)
            for a, b in zip(
                np.kron(r.phase.fresh(l), r.phase.fresh(t)), denom, strict=True
            )
        ]
        Q = lcm(*(a.denominator for a in w))
        F = gram @ np.array([int(Q * a) for a in w], dtype=object)
        assert F[0, 0] == Q
        D = np.array([Q * (1 << (8 * n)) for n, _ in r.DATES], dtype=object)
        full.append((F[1:, 1:] * Q - np.outer(F[0, 1:], F[0, 1:]), D))
    return full


def certificates(p=1000033):
    out = []
    zeros = []
    for row_id, ((G, d), A) in enumerate(zip(raw(), tables(p), strict=True)):
        check = (
            A
            * np.array(d % p, dtype=np.int64)[:, None]
            % p
            * np.array(d % p, dtype=np.int64)[None, :]
            % p
        )
        assert all(G[i, j] % p == check[i, j] for i, j in r.PAIRS)
        missing = [[i, j] for i, j in r.PAIRS if G[i, j] == 0]
        if missing:
            zeros.append({"row": row_id, "pairs": missing})
        row = []
        for n, w in PANELS:
            power = 2 if w == 1 else 1
            if any(i < n and j < n for i, j in missing):
                row.append(None)
                continue
            T = np.array(
                [
                    [
                        pow(int(G[i, j]) if w == 0 else abs(int(G[i, j])), -power, p)
                        if i != j
                        else 0
                        for j in range(n)
                    ]
                    for i in range(n)
                ]
            )
            row.append(determinant(T, p))
        out.append(row)
    return {"prime": p, "columns": PANELS, "zero_entries": zeros, "determinants": out}


if __name__ == "__main__":
    data = certificates()
    r.write("exact", data)
    print([sum(bool(x) for x in a) for a in zip(*data["determinants"], strict=True)])
