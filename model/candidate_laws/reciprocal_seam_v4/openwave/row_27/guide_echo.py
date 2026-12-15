"""A two-colour, phase-marked return measured on C's own continuing record."""

import json
from pathlib import Path
import numpy as np
import sympy as sp

from ..row_26 import guide_balance as g
from . import seven_probe as p

OUT = Path(__file__).with_suffix(".json")
B, C, D = p.B, p.C, p.D
SITES = np.arange(7)
LAYERS = g.a.LAYERS
# Multiply all expectations by seven. Entries on this short window are dyadic.
CARDS = np.stack([(np.eye(7) + np.ones((7, 7))) / 2, *g.directions()])
SCALE = 2**20


def lift(k):
    """Recolour k at C to 3, with zero amplitude if the launch misses."""
    if k == 2:
        return np.outer(np.eye(7)[C], np.eye(7)[C]).astype(complex)
    assert k == 1
    u = np.eye(49, dtype=complex)[:, 7 * SITES + C]
    u[:, C] = 0
    return u


def rendezvous(t, r):
    return 1 + next(
        j
        for j in range(t, t + 4)
        if any("C" in edge and p.NAMES[r] in edge for edge in LAYERS[j % 4])
    )


def trace(t, r, k):
    """Two signed return quadratures after contrasting the relay signs.

    First m is immediately after the relay encounter. A fresh copy for each
    stop. Returned coefficient pairs are the intercept and value at cosine 1.
    """
    m = rendezvous(t, r)
    v = g.f.propagator(LAYERS, 5, t)
    rho = v @ CARDS @ v.conj().T
    j = lift(k)
    miss = np.eye(7) - j.conj().T @ j
    loc = p.TAG if k == 1 else SITES
    tag = j.copy()
    unmarked = np.eye(7)
    table = []
    for step in range(t, m + 9):
        if step == m:
            # Linear contrast (+mirror minus -mirror)/2 on the tagged arm.
            tag[loc != r] = 0
        if step >= m:
            read = unmarked.conj().T @ j.conj().T @ tag
            table.append(np.einsum("aij,zji->az", np.stack([miss @ read, read]), rho))
        unmarked = g.f.propagator(LAYERS, step, step + 1) @ unmarked
        if k == 2:
            tag = g.f.propagator(LAYERS, step, step + 1) @ tag
        else:
            for e in LAYERS[step % 4]:
                tag = p.turn(tag, e) / (1 + 1j)
    return np.stack(table)


def encode(h):
    r = SCALE * np.stack((h.real, h.imag), axis=-1)
    np.testing.assert_array_equal(r, np.rint(r))
    return r.astype(int).tolist()


def exact(x):
    a, b = encode(np.asarray(x))
    return (a + sp.I * b) / SCALE


def obstruction(pair, lag):
    """Real determinant on X/7,Y/7 after gain cancellation, at the given lag."""
    gradients = []
    for h in pair:
        u, v = ([exact(x) for x in h[j, 1]] for j in [4, 4 + lag])
        assert u[0] != 0
        gradients.append([(u[0] * v[i] - v[0] * u[i]) / u[0] ** 2 for i in [1, 2]])
    x, y = (sp.expand_complex(i - j) for i, j in zip(*gradients, strict=True))
    return sp.im(sp.conjugate(x) * y)


def receipt():
    table = {}
    for t in (5, 6):
        for r in [B, D]:
            m = rendezvous(t, r)
            pair = [trace(t, r, k) for k in [1, 2]]
            table[f"C{t}-{p.NAMES[r]}{m}"] = dict(
                launch=t,
                relay=m,
                stops=list(range(m, m + 9)),
                quadratures=encode(np.stack(pair)),
                first_return=m + 4,
                raw_next_det=str(obstruction(pair, 1)),
                sweep_det=str(obstruction(pair, 4)),
            )
    return dict(
        manifest_sha256=g.a.DATA["manifest_sha256"],
        holders=[x["offset"] for x in g.a.DATA["records"]],
        letters=p.NAMES,
        layers=LAYERS,
        denominator=7 * SCALE,
        axes=[
            "launch colour 1,2",
            "stop",
            "cosine 0, extrapolated 1",
            "reference, X/7, Y/7",
            "real, imaginary",
        ],
        windows=table,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
