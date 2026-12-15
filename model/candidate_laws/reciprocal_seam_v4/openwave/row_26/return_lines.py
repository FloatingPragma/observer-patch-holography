"""Recover local unit-circle spectral lines from signed binary probabilities."""

from functools import cache
import json
from pathlib import Path

import sympy as sp

from . import phase_source as phases

OUT = Path(__file__).with_suffix(".json")
Z = sp.Symbol("z")


def evolution():
    def turn(start):
        swap = sp.eye(6)
        for j in range(start, 5, 2):
            swap.row_swap(j, j + 1)
        return (sp.eye(6) + sp.I * swap) / (1 + sp.I)

    return (turn(0) * turn(1)).expand()


def passes(control=False):
    """Plus/minus pi/6 launch, same analyzer at 288 after n free sweeps."""
    f = evolution()
    if control:
        f = sp.diag(1, 1, 1, 1, 1, -1) * f
    v = sp.eye(6)[:, 0]
    out = []
    for _ in range(8):
        a, b = v[0].as_real_imag()
        out.append(tuple((2 + sp.sqrt(3) * a - sign * b) / 4 for sign in (1, -1)))
        v = (f * v).expand()
    return out


def decode(panel):
    return [
        ((p + q - 1) * 2 / sp.sqrt(3) + sp.I * (q - p) * 2).expand() for p, q in panel
    ]


def gram(m):
    return sp.Matrix(
        len(m), len(m), lambda j, k: m[k - j] if j <= k else m[j - k].conjugate()
    )


def recover(m):
    """Moment inversion uses no model eigenvalues and no seventh sweep."""
    g = gram(m)
    assert m[0] == 1 and g[:-1, :-1].det() > 0
    (null,) = g.nullspace()
    poly = sum(x * Z**j for j, x in enumerate(null))
    nodes = sp.roots(poly, Z)
    assert len(nodes) == len(m) - 1
    weights = {}
    for z in nodes:
        assert (z * z.conjugate()).expand() == 1
        # Integrate each cardinal polynomial against the recovered moments.
        h = sp.div(poly, Z - z, Z, extension=True)[0]
        num = sum(h.expand().coeff(Z, j) * a for j, a in enumerate(m[:-1]))
        den = h.subs(Z, z).expand()
        weight = sp.radsimp(
            (num * den.conjugate()).expand() / (den * den.conjugate()).expand()
        ).expand()
        assert weight > 0
        weights[z] = weight
    assert sum(weights.values()) == 1
    held = -sum(c * a for c, a in zip(null[:-1], m[1:], strict=True))
    return poly, weights, held.expand()


@cache
def report():
    chart = json.loads(phases.OUT.read_bytes())["chart"]
    assert chart["holders"] == list(phases.s.PATH)
    data = passes()
    m = decode(data)
    poly, weights, held = recover(m[:-1])
    assert held == m[-1]
    changed = decode(passes(True))
    return dict(
        chart=chart,
        local_writes=list(range(0, 15, 2)),
        signed_passes=[[str(a), str(b)] for a, b in data],
        moments=list(map(str, m)),
        determinant=str(gram(m[:6]).det()),
        inverse_trace=str(gram(m[:6]).inv().trace()),
        polynomial=str(poly),
        normalized_weights={str(z): str(weights[z]) for z in sorted(weights, key=str)},
        predicted_seventh=str(held),
        with_far_flip=list(map(str, changed)),
        local_first=str(m[1]),
        normalized_trace_first=str(evolution().trace() / 6),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
