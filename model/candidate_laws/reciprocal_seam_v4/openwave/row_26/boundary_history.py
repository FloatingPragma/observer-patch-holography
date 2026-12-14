"""Recover the nested sign records using two delayed endpoint experiments."""

from functools import cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from . import boundary_volume as v

OUT = Path(__file__).with_suffix(".json")
STOPS = (8, 12, 20, 22, 24, 34, 38)
TIMES = tuple(range(4, 39, 2))
COINS = 12
# Relative changes in c_4,...,c_16. Separate the positive cone before 38.
WITNESS = (22082, 101, 5225, 33086, 31228, 16359, 21886)
# Regional weights in (x,y) coordinates.
REGIONS = Matrix([[6, 48, 122], [12, 42, 68]])


def integers(a):
    assert np.max(abs(a)) < 2**42 and np.array_equal(a, a.round())
    return a.astype(np.int64).astype(object)


def probes():
    """Binary traces before the common-plane average."""
    swap = v.s.o.swaps(2)
    eye = np.eye(32)
    f = eye
    for j in (0, 2, 1, 3):
        f = f + 1j * swap(j, j + 1) @ f
    z = eye
    terms = [z]
    for _ in range(5):
        z = f @ z
        terms.extend([z + z.conj().T, 1j * (z - z.conj().T)])
    terms = np.array(terms)
    trace = np.trace(terms, axis1=1, axis2=2).real
    xy = np.column_stack(
        [np.einsum("ijk,kj->i", terms, eye - swap(j, j + 1)).real for j in (0, 2)]
    )
    return (
        Matrix(integers(trace)),
        Matrix(integers(xy)) / 2,
        (terms[:, :16, :16] + terms[:, 16:, 16:]),
    )


@cache
def calibration():
    """Exact 11 × 18 table of unnormalized gains and two local odds."""
    n, xy, env = probes()
    er, ei = integers(env.real), integers(env.imag)
    binary = np.array([j for j in range(81) if "2" not in np.base_repr(j, 3)])
    u = np.eye(243, dtype=complex)[:, np.r_[binary, binary + 81, binary + 162]]
    cols = []
    for t in range(1, max(TIMES) + 1):
        for j in range((t - 1) % 2, 4, 2):
            u = u + 1j * u[v.SWAPS[j]]
        if t not in TIMES:
            continue
        # Close the sender-to-receiver wire, retaining all three input colours.
        k = sum(u[3 * binary + j, 16 * j : 16 * (j + 1)] for j in range(3))
        a, b = integers(k.real), integers(k.imag)
        gram_r = a.T @ a + b.T @ b
        gram_i = a.T @ b - b.T @ a
        tr = (er * gram_r.T - ei * gram_i.T).sum(axis=(1, 2))
        cols.append((Matrix(tr) / (4**t) - n) / 8)
    return n, xy, Matrix.hstack(*cols)


@cache
def decode():
    n, xy, c = calibration()
    table = n.row_join(c[:, [TIMES.index(t) for t in STOPS]])
    sol, free = table.gauss_jordan_solve(xy)
    assert free.rows == 0 and table * sol == xy
    w = -sol[1:, :]
    assert min(w) > 0 and min(sol[0, :]) > 1
    assert max(sum(w[:, j]) for j in range(2)) < COINS
    return sol[0, :], w


def earlier():
    n, xy, c = calibration()
    rows = n.row_join(c[:, :7])
    coeff, _ = rows.gauss_jordan_solve(c.row_join(xy * REGIONS))
    change = Matrix([[0, *WITNESS]]) * coeff
    assert min(change[:, :17]) > 0 and min(change[:, 18:20]) > 0
    return change


def hits(rho, reverse):
    """Marginal hit rates at fixed stops, each on separately prepared copies."""
    ray = v.HELD if reverse else v.BASIS[0]
    start = v.visit(rho, 0) if reverse else rho
    sender, receiver = (4, 0) if reverse else (0, 4)
    ix = v.INDEX[sender]
    env = sum(start[np.ix_(i, i)] for i in ix)
    arm = np.outer(ray, ray.conj())
    x = np.empty_like(start, dtype=complex)
    x[ix[:, None, :, None], ix[None, :, None, :]] = arm[:, :, None, None] * env
    out = []
    for j in range(max(TIMES)):
        x = v.visit(x, j + int(reverse))
        if j + 1 in TIMES:
            out.append(np.vdot(ray, v.local(x, receiver) @ ray).real)
    return np.array(out)


def predict(h):
    k, w = decode()
    c = (3 * h[[TIMES.index(t) for t in STOPS]] - 1) / 2
    pooled = c @ np.array(w, float) / COINS
    x, y = np.array(k, float)[0] - COINS * pooled
    odd = np.array([x, x, (x + y) / 2, y, (x + y) / 2, y, x, x])
    return pooled, odd


def read():
    prior = json.loads(v.OUT.read_bytes())
    (r, u, m), _, _ = v.mixtures()
    k, w = decode()
    cases = {}
    p0 = v.r.channels(r)[0, 6:].sum()
    s = np.log((1 - p0) / (2 * p0))
    for name, z in zip(("reference", "uniform", "matched"), (r, u, m), strict=True):
        h, reverse = hits(z, False), hits(z, True)
        pooled, odd = predict(h)
        direct = v.r.channels(z)
        slope = s * v.r.tickets() @ (odd - p0) / v.r.BUDGET
        assert np.max(abs(reverse - h)) < 1e-12
        assert np.max(abs(odd - direct[:, 6:].sum(axis=1))) < 1e-12
        assert np.max(abs(slope - v.slopes(r, [z])[0])) < 1e-12
        cases[name] = dict(
            forward=v.pack(h),
            reverse=v.pack(reverse),
            contrast=v.pack(pooled),
            odd=v.pack(odd),
            slopes=v.pack(slope),
        )
    return dict(
        chart=prior["chart"],
        prior_sha256=sha256(v.OUT.read_bytes()).hexdigest(),
        scale=v.SCALE,
        counts=list(TIMES),
        lottery_counts=list(STOPS),
        constants=v.pack(np.array(k, float)[0]),
        stop_probabilities=v.pack(np.array(w, float) / COINS),
        earlier_direction=list(WITNESS),
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
