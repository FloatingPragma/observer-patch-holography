"""Bound an inverse modular reading using finite covariance counters alone."""

from decimal import Decimal as D, localcontext
import numpy as np

GRID = 10**13
SCALE = 10**6


def digit(x):
    return np.rint(np.array(x) * GRID).astype(np.int64)


def g(y):
    if y <= D("0.25"):
        return D(0)
    nu = y.sqrt()
    return 1 / (nu * ((nu + D("0.5")) / (nu - D("0.5"))).ln())


def product(a, b, exp=2):
    return D(int(a @ b)) / D(GRID**exp)


def norm(v, exp=1):
    return product(v, v, exp * 2).sqrt()


def seeds(X, P, u):
    # Trial vectors only. A bad eigensolver gives wider intervals.
    L = np.linalg.cholesky(X.astype(float) / GRID)
    w, U = np.linalg.eigh(L.T @ (P.astype(float) / GRID) @ L)
    v = (L @ U) * (U.T @ np.linalg.solve(L, u.astype(float) / GRID))
    mask = w > 0.25000000001
    return digit(v[:, mask]).astype(object), digit(w[mask]).astype(object)


def certify(X, P, u):
    with localcontext() as ctx:
        ctx.prec = 65
        X, P, u = (np.array(a, dtype=object) for a in (X, P, u))
        assert (X == X.T).all() and (P == P.T).all()
        V, b = seeds(X, P, u)
        return enclose(X, P, u, V, b)


def enclose(X, P, u, V, b):
    """Exact integer matrix products. Bound the whole unresolved tail at once."""
    n = len(u)
    delta = D(n) / GRID
    x = D(int(max(abs(X).sum(axis=1)))) / GRID
    p = D(int(max(abs(P).sum(axis=1)))) / GRID
    h = delta * (x + p + delta)
    pmax = p + delta
    err = product(u, u) * delta
    all_upper = product(u, P @ u, 3) + err
    assert all_upper > 0
    R = X @ (P @ V) - GRID * (V * b)
    budget = []
    for v, y, r in zip(V.T, b, R.T, strict=True):
        lam = D(int(y)) / GRID
        slope = g(lam) / (lam - D("0.25"))
        budget.append((g(lam), slope * pmax.sqrt() * (norm(r, 3) + h * norm(v))))
    # Sum trials from largest eigenvalue down. The valid enclosures overlap.
    accum = np.zeros(n, dtype=object)
    tail = u.copy()
    cost = lower = D(0)
    upper = all_upper
    weighted = [D(0)] * n
    for j in range(len(b) - 1, -1, -1):
        v = V[:, j]
        weight, error = budget[j]
        cost += error
        for i, y in enumerate(v):
            weighted[i] += weight * D(int(y)) / GRID
        accum += v
        tail = u - accum
        if j and b[j - 1] > GRID // 4 + GRID // 10000:
            continue
        pu = P @ (u + tail)
        cross = sum(
            w * D(int(y)) / D(GRID**2) for w, y in zip(weighted, pu, strict=True)
        )
        width = cost * pmax.sqrt() * norm(u + tail) + delta * sum(
            w * w for w in weighted
        ).sqrt() * norm(u + tail)
        pt = P @ tail
        m = product(tail, pt, 3)
        dm = delta * product(tail, tail)
        energy = product(pt, X @ pt, 5)
        de = (delta * pmax * pmax + x * delta * (2 * p + delta)) * product(tail, tail)
        rem = m + dm
        if m > dm:
            rem *= g((energy + de) / (m - dm))
        lower = max(lower, cross - width)
        upper = min(upper, cross + width + rem)
    assert 0 <= lower <= upper
    return lower, upper


def quotient(bounds, w, u):
    with localcontext() as ctx:
        ctx.prec = 65
        u = np.asarray(u, dtype=object)
        a = np.asarray(w, dtype=object)
        assert min(w) > 0
        # The digitized linear functional and reference weights are the instrument.
        disk = product(a, u * u, 3) - product(a, u) ** 2 / (D(int(sum(a))) / GRID)
        assert disk > 0
        return [int(bounds[0] * SCALE / disk) - 1, int(bounds[1] * SCALE / disk) + 2]
