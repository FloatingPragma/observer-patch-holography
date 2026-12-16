"""Test a common modular rate against local ordered probes of exchange Q."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import neutral_balance as n
from ..row_26 import crossing_bit as cb
from ..row_26.regional_null import directions

OUT = Path(__file__).with_suffix(".json")
L, R = n.T[:2]
KICKS = (L, R, L @ R)
# First two questions after B, then the right-hand question after BA or BABA.
ASK = ((n.B, 0), (n.B, 2), (n.F, 3), (n.F @ n.F, 3))


def kick_effects():
    return [n.pull(u, n.Q) - n.Q for u in KICKS]


def ordered():
    follow = [n.pull(u, n.P[j]) for u, j in ASK]
    return [1j * (n.P[1] @ y - y @ n.P[1]) for y in follow]


def certificate():
    """Exact on the four-dimensional steady, exterior-matched difference space."""
    a, b, c = kick_effects()
    x, y, z, late = ordered()
    residual = [
        7 * a + 17 * b + 32 * c,
        2 * n.Q - 21 * a + 53 * b,
        a - 4 * x,
        b - 4 * (x + y),
        z - 9 * x - 12 * y,
    ]
    matched = cb.matched()
    assert matched.ncols() == 4
    assert (n.flat(residual, 2**22) * matched).is_zero()
    assert (n.flat([a, b], 2**15) * matched).rank() == 2
    assert (n.flat([a, b, late], 2**24) * matched).rank() == 3
    # Complement commutes with every exchange. It spans the remaining kernel.
    u = n.ID[::-1]
    assert np.array_equal(n.pull(n.F, u), u)
    assert not np.any(n.P @ u - u @ n.P)
    assert not np.any(np.diag(u))
    for g in (n.ID, n.B):
        for p in n.basis([0, 1, 4, 5]):
            assert np.vdot(n.pull(g, p), u) == 0
    assert np.vdot(n.Q, a) == -20
    assert np.vdot(n.Q, u) == np.vdot(late, u) == 0


def read(rho):
    def mean(e):
        return float(np.vdot(e, rho).real)

    changes = [mean(v) for v in kick_effects()]
    rates = [[mean(n.pull(g @ k, n.P[j])) for k in (R, R.conj().T)] for g, j in ASK]
    return dict(
        Q=mean(n.Q),
        kicks=changes,
        one_three=rates,
        signed=[(a - b) / 2 for a, b in rates],
    )


def report():
    certificate()
    d = cb.launch_directions()
    v, u = directions()
    blank = n.ID / 20
    data = {}
    for label, delta in (("F", d["F"]), ("R", d["R"]), ("V0", v), ("U", u)):
        rho = blank + delta / 2048
        np.linalg.cholesky(rho)
        data[label] = read(rho)
    # Supplied positive control, outside the matched family.
    beta = 1 / 8
    thermal = expm(-beta * n.Q)
    return dict(
        manifest=json.loads(cb.INPUTS.read_text())["manifest"],
        entry="1235",
        blank=read(blank),
        matched=data,
        beta=beta,
        control=read(thermal / thermal.trace()),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
