"""A sector label before and after five writes on the nine-holder singlet."""

from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from . import singlet_modes as s

n = s.n
OUT = Path(__file__).with_suffix(".json")
ENDS = (("GHI", "DG"), ("BFA", "BC"))


def sectors(group):
    """Six times each orthogonal sector projector in determinant coordinates."""
    i, j, k = group
    x, y, z = n.swap(i + j), n.swap(i + k), n.swap(j + k)
    even = n.EYE + x @ y + y @ x
    return [even + x + y + z, even - x - y - z, 6 * n.EYE - 2 * even]


def controls():
    base, _, scale = n.preparation()
    yield base[0], 42 * scale
    forward, backward = n.sweep(), (n.EYE, 0 * n.EYE)
    for edge in reversed(n.VISITS):
        backward = n.multiply((n.EYE, -n.swap(edge)), backward)
    left = right = (n.EYE, 0 * n.EYE)
    for k in range(1, 5):
        left, right = n.multiply(forward, left), n.multiply(backward, right)
        re = left[0] + right[0]
        yield 42 * re - re.trace() * n.EYE, 2 * 42**2 * 16**k


def table(group, edge, source):
    """Tr(P_i rho P_i T† P_j T). Real effects, including the diagonal."""
    a, den = source
    blocks = sectors(group)
    x = n.swap(edge)
    out = np.empty((3, 3), dtype=object)
    for i, j in product(range(3), repeat=2):
        p, q = blocks[i], blocks[j]
        effect = p @ x @ q @ x @ p
        if i == j:
            effect += 36 * p
        out[i, j] = Fraction(int(np.sum(a * effect.T)), 432 * den)
    return out


def symmetric(t):
    """Real symmetrized two-time comparison on a stationary input."""
    mid = (t + t.T) / 2
    mid += np.diag(t.sum(1) - mid.sum(1))
    return mid


def report():
    prior = json.loads(s.OUT.read_text())
    assert prior["manifest_sha256"] == n.reg.DIGEST
    blind = np.array([list(map(Fraction, row["Y"])) for row in prior["held"]["nulls"]])
    sources = list(controls())
    ends = {}
    rows = []
    for group, edge in ENDS:
        blank, *deltas = [table(group, edge, p) for p in sources]
        deltas = np.array(deltas)
        assert list(blank.sum(1)) == [Fraction(j, 27) for j in (10, 1, 16)]
        assert np.all(deltas[:, 0].sum(1) == deltas[:, 1].sum(1))
        assert np.all(deltas[:, 2, 0] == deltas[:, 2, 1])
        initial = deltas[:, 0].sum(1)
        incoming = deltas[:, 2, 0]
        assert not any(blind @ initial)
        rows.extend([initial, incoming])
        vertices = [blank + sign * d / 16 for d in deltas for sign in (-1, 1)]
        margin = min(v[0, 2] - v[2, 0] for v in vertices)
        floor = min(min(symmetric(v).diagonal()) for v in vertices)
        assert margin > Fraction(9, 100) and floor > Fraction(15, 1000)
        ends[group] = dict(
            blank=blank.tolist(),
            slopes=deltas.tolist(),
            outgoing_minus_incoming_symmetric_min=margin,
            symmetrized_diagonal_min=floor,
            blind_incoming=(blind @ incoming).tolist(),
        )
    matrix = sp.Matrix(np.array(rows).tolist())
    assert matrix.rank() == 4
    inverse = matrix.inv()
    gains = [sum(map(abs, r)) for r in inverse.tolist()]
    return dict(
        release=prior["release"],
        manifest_sha256=n.reg.DIGEST,
        order=prior["order"],
        holders=prior["holders"],
        labels=["symmetric", "alternating", "mixed"],
        ends=ends,
        determinant=matrix.det(),
        inverse=inverse.tolist(),
        gain=gains,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
