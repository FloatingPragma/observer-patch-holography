"""Enclose the regional entropy response from Level 202 records."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import lcm
from mpmath import iv
import networkx as nx
import numpy as np
from . import chart


def project(mass, B, V, zero):
    # The eigensolver proposes a Gram factor only. The residual uses
    # exact integers, including on a different BLAS implementation.
    h = np.sqrt(mass)
    eig, P = np.linalg.eigh(B / np.outer(h, h))
    eig = np.maximum(0, eig)
    if zero:
        eig[0] = 0.0
    scale = 10**15
    factor = (eig / (1 - eig / 36)) ** 0.25
    Z = np.rint((P * h[:, None]) * factor * scale).astype(np.int64).astype(object)
    if zero:
        Z[0] = -sum(Z[1:])
    X = Z @ Z.T
    M = lcm(*mass)
    d = np.array([M // i for i in mass], dtype=object)
    R = 36 * M * np.eye(len(B), dtype=object) - d[:, None] * B
    rem = ((X * d) @ X) @ R - 36 * M * M * scale**4 * B.astype(object)
    denominator = 36 * M * M * scale**4
    err = Q(1, 10**9)
    assert sum(int(t) ** 2 for t in rem.ravel()) * 90**2 * 10**18 < denominator**2
    metric = V.T @ (V * np.array(mass, dtype=object)[:, None])
    est = (V.T @ X @ V) * Q(1, scale**2)
    return est, err * metric


def maps(mass, B, D):
    assert nx.diameter(nx.from_numpy_array(B)) <= 8 and sum(mass) <= 300
    assert all(B[i, i] + D[i] <= 6 * v for i, v in enumerate(mass))
    S = B + np.diag(D)
    L = np.array(
        [[Q(int(c), m) for c in line] for line, m in zip(S, mass, strict=True)]
    )
    v = np.zeros((len(B), 1), dtype=object)
    v[0] = Q(1)
    v1 = L @ v - 6 * v
    V = np.hstack([v, v1, L @ v1])
    assert not np.any(V[D > 0])
    F = V[:, :2].T @ S @ V[:, :2]
    assert F.tolist() == [[6, Q(44, 19)], [Q(44, 19), Q(2956, 361)]]
    cuts = []
    for outer in [0, 2]:
        x, err = project(mass, B + outer * np.diag(D), V, outer == 0)
        cuts.append(x + (-1 if outer == 0 else 1) * err)
    mid = (cuts[1] + cuts[0]) * Q(1, 2)
    gap = (cuts[1] - cuts[0]) * Q(1, 2)
    basis = np.eye(3, 2, dtype=object)
    T = np.array([[6, 0], [1, 0], [0, 1]], dtype=object)

    def enclose(P, r):
        cross = basis.T @ mid @ P
        center = (cross + cross.T) * Q(1, 2)
        spread = (r * (basis.T @ gap @ basis) + (P.T @ gap @ P) / r) * Q(1, 2)
        return center - spread, center + spread

    return F, enclose(T, Q(1, 4)), enclose(basis - T * Q(1, 36), Q(1))


def real(x):
    f = Q(x)
    return iv.mpf(f.numerator) / f.denominator


def log_price(square):
    nu = iv.sqrt(square)
    assert nu > 1
    return iv.ln((nu + 1) / (nu - 1)) / nu


def score(F, H, J):
    # Integrate the two diagonal blocks of the inverse pencil. The
    # Schur complements have the same two poles.
    def mat(x):
        return iv.matrix([[real(v) for v in row] for row in x])

    F, H, J = map(mat, (F, H, J))
    T = F**-1 * J * F**-1 * H
    tr = T[0, 0] + T[1, 1]
    det = T[0, 0] * T[1, 1] - T[0, 1] * T[1, 0]
    root = iv.sqrt(tr**2 - 4 * det)
    a, b = (tr - root) / 2, (tr + root) / 2

    def integrate(u, v):
        c = u[1, 1]
        d = (F * v**-1 * F)[1, 1]
        factor = iv.det(u) / det
        return ((c - a * d) * log_price(a) + (b * d - c) * log_price(b)) / (
            factor * (b - a)
        )

    return (36 / iv.sqrt(5) * integrate(H, J) + iv.sqrt(5) * integrate(J, H)) / 4


def one(F, H, J):
    nu = iv.sqrt(real(H[0, 0]) * real(J[0, 0])) / 6
    return (
        log_price(nu * nu)
        * nu**2
        / 4
        * (36 / iv.sqrt(5) / real(H[0, 0]) + iv.sqrt(5) / real(J[0, 0]))
    )


def middle(F, H, J):
    # The middle flux time window has a one-dimensional centre.
    # Retain p_0,q_0 and the commuting z=b_1-k b_0.
    k = F[1, 0] / 6
    cov = [[0] * 4 for _ in range(4)]
    for i in range(2):
        for j in range(2):
            cov[i][j] = H[i, j]
            cov[i + 2][j + 2] = J[i, j]
    W = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [-k / 6, Q(1, 6), -k, 1]], dtype=object)
    A = W @ np.asarray(cov, dtype=object) @ W.T
    b = A[:2, 2]
    t = A[2, 2]
    E = A[:2, :2] - np.outer(b, b) / t
    K = W[:, ::2]
    K = K[:2] - np.outer(b, K[2]) / t
    det = E[0, 0] * E[1, 1] - E[1, 0] * E[0, 1]
    assert t > 0 and E[0, 0] > 0 and det > 36
    inv = np.array([[E[1, 1], -E[0, 1]], [-E[1, 0], E[0, 0]]], dtype=object) / det
    projection = K.T @ inv @ K
    nu = iv.sqrt(real(det)) / 6
    score = (
        log_price(nu * nu)
        * nu**2
        / 4
        * (
            36 * real(projection[0, 0]) / iv.sqrt(5)
            + iv.sqrt(5) * real(projection[1, 1])
        )
    )
    centre = real(k * k / (2 * t)) * (1 / iv.sqrt(5) + iv.sqrt(5))
    return score + centre, centre


def run(full=False):
    m = chart.m
    raw = (chart.HERE / "contacts.json").read_bytes()
    meta = []
    for depth in (4, 5):
        shells, mass, B, D = chart.chart(full, depth)
        F, H, J = maps(mass, B, D)
        bounds = []
        for i in (1, 0):
            for mat in [H[i], J[i]]:
                assert mat[0, 0] > 0 and mat[0, 0] * mat[1, 1] > mat[1, 0] ** 2
            two, centre = middle(F, H[i], J[i])
            bounds.append([one(F, H[i], J[i]), two, score(F, H[i], J[i]), centre])
        # Record pre-rounded outward intervals, independent of BLAS.
        intervals = (
            [
                ("2.706", "2.727"),
                ("4.267", "4.405"),
                ("5.850", "7.077"),
                ("0.0497", "0.0506"),
            ]
            if depth == 4
            else [
                ("2.709", "2.719"),
                ("4.284", "4.351"),
                ("5.939", "6.293"),
                ("0.0498", "0.0503"),
            ]
        )
        for (lo, hi), a, b in zip(intervals, *bounds, strict=True):
            assert real(lo) < a <= b < real(hi)
        meta.append(
            dict(
                shells=shells,
                faces=len(B),
                cut_contacts=int(D.sum()),
                scores_per_K=list(map(list, intervals[:3])),
                middle_centre_per_K=list(intervals[3]),
            )
        )
    # One increment of the bulk coefficient per calibrated paired count.
    theta = 2 * iv.atan2(iv.sqrt(5), 5)
    assert real("1.320") < iv.pi * theta / 2 < real("1.322")
    # Recover the on-source and blank covariance contrasts independently.
    from ..weak import read as weak

    x = weak.signals(weak.WORDS[8])
    W = weak.energy_proof(weak.WORDS[8])
    assert sum(w * (6 * u) ** 2 for u, v, w in x) == 324 * W / 5
    assert sum(w * (v - u) ** 2 for u, v, w in x) == 9 * W
    assert not sum(w * u * (v - u) for u, v, w in x)
    return dict(
        release=m.RELEASE,
        run=m.RUN,
        manifest_sha256=m.PIN,
        contacts_sha256=sha256(raw).hexdigest(),
        owners_checked=len(json.loads(raw)),
        rim=77348,
        durations=[1, 2, 3],
        sample_work=str(W),
        commutator_over_18i=[[str(t) for t in row] for row in F],
        surveys=meta,
        angular_coefficient=["1.320", "1.322"],
        min_one_error_per_K="0.01",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    report = run(args.full)
    if args.verify:
        assert report == json.loads((chart.HERE / "readings.json").read_text())
        print("Checked the three nested windows against both exterior bounds.")
    else:
        print(json.dumps(report, indent=2))
