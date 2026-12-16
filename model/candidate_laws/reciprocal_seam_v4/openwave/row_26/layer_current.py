"""A moving dipole with matched exterior records for three successive cuts."""

import json
from pathlib import Path

import numpy as np

from ..row_23 import neutral_stress as stress
from .crossing_bit import INPUTS

n = stress.nb
OUT = Path(__file__).with_suffix(".json")
A, B, C = n.ID[[0, 2, 4]]  # 000444, 004404, 040044


def branches(sign):
    """First isolate 34, then take twice the same isolated turn on 45 or 23."""
    swapped = n.swap(2) @ A
    for j, x in zip((3, 1), ((swapped, A) if sign == 1 else (A, swapped)), strict=True):
        yield n.T[j] @ n.T[j] @ n.T[2] @ x


def prepare(sign):
    return sum(np.outer(x, x.conj()) for x in branches(sign)) / 2


def read(x, t):
    q, j, h = stress.frame(1 - t % 2)

    def means(ops):
        return np.einsum("aij,ji->a", ops, x).real.tolist()

    return dict(
        q=means(q),
        current=means(j),
        pressure=means(h),
        odd=means(n.P),
        upper=means([stress.letter(i) for i in range(1, 7)]),
    )


def report():
    data = json.loads(INPUTS.read_text())
    pair = [prepare(sign) for sign in (1, -1)]
    diff = 1j * (np.outer(A, B - C) - np.outer(B - C, A))
    assert np.array_equal(2 * (pair[0] - pair[1]), diff)
    outside = list(n.basis([0, 1, 4, 5]))
    stops = []
    for t, gate in enumerate((n.B, n.A, n.B, n.A)):
        delta = pair[0] - pair[1]
        same = all(np.vdot(e, delta) == 0 for e in outside)
        assert same == (t < 3)
        r = read(delta, t)
        if t < 3:
            assert not np.any(delta.diagonal()) and not any(r["odd"])
        p, m = [read(x, t) for x in pair]
        assert sum(p["q"]) == sum(m["q"]) == 3.5
        stops.append(dict(t=t, exterior_equal=same, change=r, plus=p, minus=m))
        pair = [gate @ x @ gate.conj().T for x in pair]
    return dict(
        manifest=data["manifest"],
        entries=[s["entry"] for s in data["sources"]],
        stops=stops,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
