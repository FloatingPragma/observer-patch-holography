"""Identify the common comparison rule and correct damaged groups over a byte alphabet."""

from dataclasses import dataclass
import numpy as np
from flint import nmod_mat

from .late import design, LAGS

P = 251


def inv(a):
    return pow(int(a), -1, P)


def identify(f, reply, lag):
    z = reply[3 + lag : 17 + lag]
    columns = np.vstack([f, z[:-2], z[2:]])
    r, rank = nmod_mat(columns.T.tolist(), P).rref()
    if rank == 6:
        return None
    if rank < 5 or not r[4, 4]:
        if any(r[i, 5] and all(not r[i, j] for j in range(5)) for i in range(rank)):
            return None
        raise ValueError("Underdetermined report")
    a, b, e, p, c = [int(r[i, 5]) for i in range(5)]
    if not a * b * p:
        return None
    h = b * inv(2 * a) % P
    square = p * inv(b) % P
    if (e - a * c) % P or (c - (1 - 6 * h) * square) % P:
        return None
    return a, h, square


def project(f):
    m, _ = nmod_mat(f[:, :7].tolist(), P).nullspace()
    return [[int(m[i, j]) for i in range(7)] for j in range(3)]


def matches(data):
    if data.dtype != np.uint8 or np.any(data >= P):
        raise ValueError("Use one residue per lane")
    x, f = design(data.astype(np.int64))
    rows = np.array([project(a) for a in f], dtype=np.int64)
    options = [[] for _ in x]
    for lag in LAGS:
        j = 3 + lag
        v, w = x[:, j : j + 7].T, x[:, j + 2 : j + 9].T
        for start in range(0, len(x), 64):
            block = rows[start : start + 64]
            a, b = (block @ v) % P, (block @ w) % P
            # A consistent pair must have all projected minors zero.
            possible = (a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]) % P == 0
            i, k = np.nonzero(possible)
            keep = ((a[i, 0, k] * b[i, 2, k] - a[i, 2, k] * b[i, 0, k]) % P == 0) & (
                (a[i, 1, k] * b[i, 2, k] - a[i, 2, k] * b[i, 1, k]) % P == 0
            )
            for s, t in zip(i[keep].tolist(), k[keep].tolist(), strict=True):
                d = s + start
                if d // 3 == t // 3:
                    continue
                fit = identify(f[d], x[t], lag)
                if fit is not None:
                    options[d].append((t, lag, *fit))
    return options


def totals(x):
    return x.reshape(-1, 3).sum(axis=1).repeat(3) % P


@dataclass
class Rule:
    mate: np.ndarray
    a: np.ndarray
    h: np.ndarray
    square: int
    starts: np.ndarray
    scales: np.ndarray

    def residual(self, mid, now):
        return (
            self.a * (2 * self.h * totals(now) - now)
            + (1 - 6 * self.h) * self.square * mid[self.mate]
        ) % P

    def step(self, old, mid, now):
        long = ((1 - 6 * self.h) * old + 2 * self.h * totals(old)) % P
        return ((self.residual(mid, now) + self.a * self.square * long) % P)[self.mate]

    def back(self, mid, now, new):
        common = (new[self.mate] - self.residual(mid, now)) % P
        v = common * inverse(self.a * self.square) % P
        return (v - 2 * self.h * totals(v)) * inverse(1 - 6 * self.h) % P

    def extend(self, three, start, length):
        if len(three) != 3 or start < 0 or length < start + 3:
            raise ValueError("Need a complete triple")
        out = np.empty((length, len(self.a)), dtype=np.int64)
        out[start : start + 3] = three
        for i in range(start - 1, -1, -1):
            out[i] = self.back(*out[i + 1 : i + 4])
        for i in range(start + 3, length):
            out[i] = self.step(*out[i - 3 : i])
        return out

    def correct(self, received):
        if len(received) != 15:
            raise ValueError("Use fifteen complete groups")
        if np.any((1 - 6 * self.h) % P == 0):
            raise ValueError("Singular comparison")
        for i in range(0, 15, 3):
            proposed = self.extend(received[i : i + 3], i, 15)
            if np.count_nonzero((proposed != received).any(axis=1)) <= 3:
                return proposed
        raise ValueError("Outside the promised radius")


# The field is small enough to tabulate inverses once.
_INVERSES = np.array([0] + [inv(i) for i in range(1, P)])


def inverse(v):
    r = _INVERSES[v % P]
    if not r.all():
        raise ValueError("Singular comparison")
    return r


def recover(data):
    opts = matches(data)
    if any(len(row) != 1 for row in opts):
        raise ValueError("No unique matching")
    mate, lag, a, h, squares = zip(*(r[0] for r in opts), strict=True)
    square = squares[0]
    if len(set(squares)) != 1 or pow(square, (P - 1) // 2, P) != 1:
        raise ValueError("No common square")
    n = len(data)
    off = {0: 0}
    scales = {0: 1}
    todo = [0]
    while todo:
        i = todo.pop()
        if len(set(h[3 * i : 3 * i + 3])) != 1:
            raise ValueError("Response varies by side")
        for d in range(3 * i, 3 * i + 3):
            t = mate[d]
            if mate[t] != d or lag[d] + lag[t] != 2 or (a[d] * a[t] + square) % P:
                raise ValueError("Nonreciprocal reports")
            j = t // 3
            origin = off[i] + 1 - lag[d]
            scale = scales[i] * a[d] ** 2 * inv(square) % P
            if j in off:
                if off[j] != origin or scales[j] != scale:
                    raise ValueError("Incompatible comparisons around a loop")
            else:
                off[j], scales[j] = origin, scale
                todo.append(j)
    if len(off) != n:
        raise ValueError("Disconnected comparison")
    base = min(off.values())
    return Rule(
        np.array(mate),
        np.array(a),
        np.array(h),
        square,
        np.array([off[i] - base for i in range(n)]),
        np.array([scales[i] for i in range(n)]),
    )
