"""Identify the far end of each lane and its relative origin from 22 late reports."""

from fractions import Fraction as Q
import numpy as np
from flint import fmpz_mat

LAGS = tuple(range(-3, 6))
MOD = 1000003


def design(histories):
    if histories.ndim != 3 or histories.shape[1:] != (3, 22):
        raise ValueError("Expected three lanes and 22 consecutive totals per home")
    x = histories.reshape(-1, 22)
    u = histories.sum(axis=1).repeat(3, axis=0)
    return x, np.stack([-x[:, 5:17], u[:, 5:17], x[:, 3:15], u[:, 3:15]], axis=1)


def projections(f):
    # Two integer rows killing the four input columns on the first six comparisons.
    kernel, _ = fmpz_mat(f[:, :6].tolist()).nullspace()
    return [[int(kernel[i, j]) % MOD for i in range(6)] for j in (0, 1)]


def possible(x, f):
    """Only reject nonzero integer minors. Check every survivor over the rationals."""
    rows = np.array([projections(a) for a in f], dtype=np.int64)
    small = (x % MOD).astype(np.int64)
    for lag in LAGS:
        j = 3 + lag
        v = small[:, j : j + 6].T
        w = small[:, j + 2 : j + 8].T
        for start in range(0, len(x), 64):
            block = rows[start : start + 64]
            a, b = (block @ v) % MOD, (block @ w) % MOD
            mask = (a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) % MOD == 0
            for i, k in zip(*np.nonzero(mask), strict=True):
                if (start + i) // 3 != k // 3:
                    yield int(start + i), int(k), lag


def identify(f, reply, lag):
    z = reply[3 + lag : 17 + lag]
    columns = np.vstack([f, z[:-2], z[2:]])
    reduced, d, rank = fmpz_mat(columns.T.tolist()).rref()
    if rank == 6:
        return None
    if rank < 5 or not reduced[4, 4]:
        if any(
            reduced[i, 5] and all(not reduced[i, j] for j in range(5))
            for i in range(rank)
        ):
            return None
        raise ValueError("An alternative has unresolved rank loss")
    a, b, e, p, c = (Q(int(reduced[i, 5]), int(d)) for i in range(5))
    if a == 0 or a.denominator != 1:
        return None
    h = b / (2 * a)
    if h <= 0 or c != (1 - 6 * h) * a**2 or e != a * c or p != a**2 * b:
        return None
    return int(a), h


def matches(histories):
    x, f = design(histories)
    options = [[] for _ in x]
    filtered = 0
    for i, k, lag in possible(x, f):
        filtered += 1
        value = identify(f[i], x[k], lag)
        if value is not None:
            options[i].append((k, lag, *value))
    return options, filtered


def network(options):
    if not options or any(len(row) != 1 for row in options):
        raise ValueError("No unique matching")
    n = len(options) // 3
    mates, lags, weights, rates = zip(*(row[0] for row in options), strict=True)
    if len(set(map(abs, weights))) != 1:
        raise ValueError("No common gain")
    offsets = {0: 0}
    todo = [0]
    while todo:
        i = todo.pop()
        if len(set(rates[3 * i : 3 * i + 3])) != 1:
            raise ValueError("Incompatible response rates")
        for a in range(3 * i, 3 * i + 3):
            b = mates[a]
            if mates[b] != a or lags[b] + lags[a] != 2 or weights[b] != -weights[a]:
                raise ValueError("No reciprocal partner")
            j = b // 3
            origin = offsets[i] + 1 - lags[a]
            if j in offsets:
                if offsets[j] != origin:
                    raise ValueError("Inconsistent origin on a loop")
            else:
                offsets[j] = origin
                todo.append(j)
    if len(offsets) != n:
        raise ValueError("Disconnected comparison")
    base = min(offsets.values())
    starts = np.array([offsets[i] - base for i in range(n)])
    return (
        np.array(mates),
        np.array(weights, dtype=object),
        np.array(rates, dtype=object),
        starts,
    )


def forecast(histories, fit, uniform=False):
    """Advance the whole network. All subsequent local input sums are forecasts too."""
    mates, a, h, starts = fit
    if uniform:
        h = np.full_like(h, Q(1, 5))
    width = int(starts.max())
    if width > 19:
        raise ValueError("No common interval")
    recent = np.concatenate(
        [v[:, 19 - o : 22 - o] for v, o in zip(histories, starts, strict=True)]
    )
    old, mid, now = recent.T

    def totals(x):
        return x.reshape(-1, 3).sum(axis=1).repeat(3)

    out = []
    c = (1 - 6 * h) * a**2
    for _ in range(8 + width):
        reply = (
            a * (2 * h * totals(now) - now)
            + c * (mid[mates] + a * old)
            + 2 * h * a**3 * totals(old)
        )
        new = reply[mates]
        out.append(new)
        old, mid, now = mid, now, new
    return np.stack(out[-8:])
