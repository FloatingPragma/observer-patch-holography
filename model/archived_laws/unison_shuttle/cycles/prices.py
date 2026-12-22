"""Independent opening and loop instruments, allowing feedback from prior closes."""

from functools import lru_cache

import numpy as np
from scipy.linalg import solve_banded
from scipy.sparse import csr_matrix

from .paths import past

LOOP_VAR = 39 / 25


def reading(x, v):
    return dict(value=float(x), se=float(np.sqrt(v)))


def dot(x, y):
    return np.sum(x * y)


def sq(x):
    return dot(x, x)


def kick_matrix(mesh):
    rows, cols, values = [], [], []
    for ring, ids, reverse in mesh.rings:
        rows.extend(ids.ravel())
        cols.extend(np.repeat(ring, ids.shape[1]))
        values.extend(np.where(reverse, -1, 1).ravel() * 2 / ids.shape[1])
    return csr_matrix((values, (rows, cols)), shape=(len(mesh.pair), mesh.corners))


@lru_cache(maxsize=4)
def basis(shape, indices, indptr, values):
    B = csr_matrix((np.array(values), np.array(indices), np.array(indptr)), shape=shape)
    eig, V = np.linalg.eigh((B.T @ B).toarray())
    if abs(eig[0]) > 1e-10 or eig[1] < 1e-10:
        raise ValueError("wrong cycle rank")
    return eig[1:], B @ V[:, 1:] / np.sqrt(eig[1:])


def difference(x):
    d = x.copy()
    d[1:] -= x[:-1]
    return d


def adjoint(x):
    d = x.copy()
    d[:-1] -= x[1:]
    return d


def suffix(x):
    return np.cumsum(x[::-1], axis=0)[::-1]


def calibrate(B, w):
    """Solve (A A' + 13/25 B B') eta = A w with time and edge factors."""
    T = len(w)
    if not T or not w.any():
        return np.zeros_like(w)
    eig, U = basis(B.shape, tuple(B.indices), tuple(B.indptr), tuple(B.data))
    spatial = w @ U
    rhs = difference(spatial)
    z = np.empty_like(rhs)
    bands = np.full((3, T), -1.0)
    for j, ev in enumerate(eig):
        bands[1] = 2 + 13 / 25 * ev
        bands[1, 0] -= 1
        if T == 1:
            z[:, j] = rhs[:, j] / bands[1, 0]
        else:
            z[:, j] = solve_banded((1, 1), bands, rhs[:, j], check_finite=False)
    # Off the ring subspace B' vanishes. There A' eta = w exactly.
    eta = suffix(w) + (z - suffix(spatial)) @ U.T
    residual = difference(adjoint(eta) - w) + (13 / 25) * (B @ (B.T @ eta.T)).T
    if sq(residual) > 1e-15 * max(1, sq(w)):
        raise ValueError("inaccurate work weights")
    return eta


def combine(B, y, Z, f, w, const):
    eta = calibrate(B, w)
    points = w - adjoint(eta)
    loops = -(B.T @ eta.T).T
    v = 3 * sq(points) + LOOP_VAR * sq(loops)
    estimate = const + dot(y, points) + dot(eta, f) + dot(loops, Z)
    if v > 3 * sq(w) + 1.0e-9:
        raise ValueError("precision loss")
    return reading(estimate, v)


def instruments(tape):
    # A nonterminal close can influence both the order and inclusion of a trip.
    y = (tape["lo"] + tape["hi"]) / 2
    y = np.concatenate((y[1:], tape["close"][-1:]))
    Z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    return y, Z


def gradient_work(B, f, F):
    """The noiseless part of both readings forced by ordinary charge balance."""
    _, U = basis(B.shape, tuple(B.indices), tuple(B.indptr), tuple(B.data))
    pair = 2 * np.cumsum(f, axis=0) - f
    value = dot(F, pair - (pair @ U) @ U.T) / 12
    if np.array_equal(f, F):
        net = f.sum(axis=0)
        np.testing.assert_allclose(value, sq(net - (net @ U) @ U.T) / 12, atol=1.0e-10)
    elif sq(F.sum(axis=0) - (F.sum(axis=0) @ U) @ U.T) > 1.0e-16:
        raise ValueError("nonclosing gradient")
    return float(value)


def measure(mesh, tape, f, F, back=None):
    y, Z = instruments(tape)
    B = kick_matrix(mesh)
    n = int(np.count_nonzero(F))
    out = dict(moves=n, gauss=gradient_work(B, f, F))
    # y_t estimates E_t. E_0 is fixed at zero.
    lag = np.zeros_like(F)
    lag[:-1] = F[1:]
    weights = dict(first=(lag / 6, n / 12), mid=((F + lag) / 12, 0))
    for name, (w, const) in weights.items():
        estimate = const + dot(y, w)
        variance = 3 * sq(w)
        row = dict(
            electric=reading(estimate, variance), joint=combine(B, y, Z, f, w, const)
        )
        if back is not None:
            r = np.zeros_like(F)
            for _, _, _, moves in back:
                (t, e, s), (u, j, g) = moves
                if e != j or s != -g or t >= u or np.any(f[t : u - 1, e]):
                    raise ValueError("not an isolated reversal")
                r[t - 1 : u - 1, e] += s / 6
            if name == "mid":
                r -= F / 12
            q = past.ring_weights(mesh, r)
            value = dot(q, Z)
            v = LOOP_VAR * sq(q)
            row.update(
                loop=reading(value, v), residual=reading(estimate - value, variance + v)
            )
        out[name] = row
    v = weights["first"][0] - weights["mid"][0]
    q = past.ring_weights(mesh, F / 12)
    gap = dot(q, Z)
    out["gap"] = dict(
        loop=reading(gap, LOOP_VAR * sq(q)),
        residual=reading(n / 12 + dot(y, v) - gap, 3 * sq(v) + LOOP_VAR * sq(q)),
    )
    return out
