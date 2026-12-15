"""Driven exterior triangle on the same six-holder stationary comparisons."""

from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from ..row_26 import outside_history as h

s = h.s
OUT = Path(__file__).with_suffix(".json")
EDGES = ((0, 1), (1, 4), (4, 0), (0, 4), (4, 1), (1, 0))
ROWS = [
    np.moveaxis(np.arange(729).reshape((3,) * 6), i, 0).reshape(3, -1) for i in range(6)
]


def readout(q, rho, sender):
    """Fixed first colour. The pulse keeps the other two letters coherent."""
    indices = ROWS[sender]
    p = indices[0]
    reduced = sum(rho[np.ix_(r, r)] for r in indices)
    tag = np.einsum("ij,ji", q[np.ix_(p, p)], reduced)
    blank = np.einsum("ij,ji", sum(q[np.ix_(r, r)] for r in indices), reduced) / 3
    a = np.einsum("ij,ji", q, rho)
    cross = np.einsum("ij,ji", q[p], rho[:, p])
    both = np.einsum("ij,ji", q[np.ix_(p, p)], rho[np.ix_(p, p)])
    centre = a + (2 - np.sqrt(3)) * (both - cross.real)
    return np.array([tag, blank, centre + cross.imag, centre - cross.imag]).real


def trans(trials):
    raw = np.asarray(trials) / h.UNIT
    return np.stack((1.5 * (raw[..., 0] - raw[..., 1]), raw[..., 2] - raw[..., 3]))


def bounds(y, err):
    """Arm double ratio at five. Allow err in each signed edge contrast."""
    a = np.abs(np.r_[y[1, -1, :3], y[0, -1, 3:]])
    b = np.abs(np.r_[y[0, -1, :3], y[1, -1, 3:]])
    if err < 0 or min(a.min(), b.min()) <= err:
        raise ValueError("unresolved sign")
    return [np.prod(a + e) / np.prod(b - e) for e in (-err, err)]


@lru_cache(maxsize=1)
def trial():
    contrasts = [h.density(v) for v in h.arms().values()]
    sources = [s.reference(), *contrasts]
    u = np.eye(729, dtype=complex)
    data = []
    for age in range(1, 6):
        u = s.step(u, s.A if age % 2 else s.B)
        final = {j: u[ROWS[j][0]].conj().T @ u[ROWS[j][0]] for j in (0, 1, 4)}
        data.append([[readout(final[j], rho, i) for i, j in EDGES] for rho in sources])
    return np.stack(data, axis=1)


def report():
    base, *changes = trial()
    return dict(
        unit=h.UNIT,
        edges=list(map(list, EDGES)),
        settings=["tag", "blank", "plus_pi_6", "minus_pi_6"],
        order=["minus", "plus"],
        reference=h.pack(base),
        arms={
            name: [h.pack(base + sign * d / 32) for sign in (-1, 1)]
            for name, d in zip(h.arms(), changes, strict=True)
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
