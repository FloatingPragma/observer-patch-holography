"""Reconstruct the signed colour response of disjoint observer groups."""

from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sy

from . import rim_refocus as f
from . import rim_shift as r

OUT = Path(__file__).with_suffix(".json")
CHANNELS = ("C", "D", "G", "H", "I")
PILOT = (
    sy.Matrix(
        [
            [0, 0, 2 + 2 * sy.I, 2 - 2 * sy.I, 0],
            [2 * sy.I, 1 - sy.I, -2 * sy.I, 2, 1 + sy.I],
        ]
    )
    / 4
)
LOSS = sy.Matrix([[13, 7 - sy.I], [7 + sy.I, 20]]) / 256


def turn(x, y, link):
    """Propagate Gaussian integers with denominator multiplied by two."""
    i = r.perm(link)
    return (x + x[i]) + (y - y[i]), (y + y[i]) - (x - x[i])


def contrasts(x, y, denom, site):
    w = r.words()
    i = r.m.NAMES.index(site)
    mask = w[:, i] == 1
    rows = w[mask].copy()
    rows[:, i] = 2
    dual = r.indices(rows)
    a, b = x[mask, :5], y[mask, :5]
    c, d = x[dual, 5:], y[dual, 5:]

    def gram(u, v):
        return (
            u.transpose(1, 0, 2).reshape(5, -1) @ v.transpose(1, 0, 2).reshape(5, -1).T
        )

    def total(choice):
        perm = np.arange(9) if choice == 0 else np.arange(9).reshape(3, 3).T.ravel()
        u, v = a[:, :, perm], b[:, :, perm]
        return sy.Matrix(gram(c, u) + gram(d, v)) + sy.I * sy.Matrix(
            gram(c, v) - gram(d, u)
        )

    diag, flip = total(0), total(1)
    return tuple((q / (12 * denom**2)).expand() for q in (diag + flip, diag - 3 * flip))


@lru_cache(maxsize=1)
def record():
    """Initial value at p=0 and derivative in the initial odd probability p."""
    x = f.arms().real.astype(np.int64)
    y = np.zeros_like(x)
    denom = 1
    out = {}
    for stop in range(1, 15):
        if stop >= 8:
            assert 72 * denom**2 < 2**63
            out[stop] = {c: contrasts(x, y, denom, c) for c in r.m.NAMES}
        if stop == 14:
            break
        for link in r.m.LAYERS[stop % 5]:
            x, y = turn(x, y, link)
            denom *= 2
    return out


def group(stop, sites):
    rows = record()[stop]
    return tuple(sum((rows[c][j] for c in sites), sy.zeros(5)) for j in (0, 1))


def positive(m):
    """All principal minors certify positive semidefiniteness and rank."""
    assert m == m.H
    rank = 0
    for k in range(1, 6):
        minors = [m.extract(s, s).det().expand() for s in combinations(range(5), k)]
        assert min(minors) >= 0
        if max(minors) > 0:
            rank = k
    return rank


def encode(x):
    def part(z):
        q = z * 3072
        assert all(t.is_Integer for t in q)
        return np.array(q.tolist(), dtype=int).tolist()

    return dict(real=part(sy.re(x)), imag=part(sy.im(x)))


def report():
    W = PILOT
    assert (W @ W.H).expand() == sy.eye(2)
    loss = (W.H @ LOSS @ W).expand()
    zero = sy.zeros(5)
    k, h = group(12, "CD")
    assert h == -loss
    assert all(group(n, "GHI")[1] == loss for n in range(9, 14))
    assert all(group(n, "D")[1] == -loss for n in range(9, 12))
    assert group(11, "CD") == group(12, "CD")
    for n in record():
        assert group(n, r.m.NAMES) == (sy.eye(5), zero)
    assert group(8, "GHI")[1] == zero == group(8, "ABCDEF")[1]
    early = {c: record()[8][c][1].trace() for c in "GHI"}
    assert all(early.values()) and sum(early.values()) == 0
    assert group(12, "ABEF")[1] == zero
    assert group(12, "C")[1] != zero
    assert positive(k) == positive(k + h) == 3
    assert positive(loss) == 2
    a = sy.Matrix([-1, 1, -1, 0, 1]) / 2

    def value(n):
        return (a.H @ group(n, "GHI")[1] @ a)[0].expand()

    assert value(12) > 0 > value(14)
    return dict(
        scope="Prepared colour contrasts at first return. Two disjoint estimates of one pooled response.",
        manifest_sha256=r.m.reg.DIGEST,
        sites=r.m.SUPPORT,
        receiver="CD",
        complement="ABEFGHI",
        denominator=3072,
        initial=encode(k),
        derivative=encode(h),
        early_traces={c: str(t) for c, t in early.items()},
        trace_loss=str(loss.trace()),
        loss_modes=encode(LOSS),
        source_slope_GHI={str(n): str(value(n)) for n in record()},
        witness=[-1, 1, -1, 0, 1],
        witness_norm=2,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
