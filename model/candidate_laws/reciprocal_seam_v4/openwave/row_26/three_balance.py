"""Every simultaneously stationary colour singlet and its two half-guide readings."""

from itertools import combinations
import json
from pathlib import Path

import sympy as s
from sympy.polys.matrices import DomainMatrix

from . import pair_balance as pair

OUT = Path(__file__).with_suffix(".json")
R = s.Rational


def ensembles():
    """Columns are unnormalized kets. One common divisor per ensemble."""
    d = pair.initial
    x, y = d((0, 1, 4)), d((0, 2, 3))
    u = s.Matrix.hstack(*(d((0, *j)) for j in combinations(range(1, 6), 2)))
    return (u, 360), (x - y, 48), (s.Matrix.hstack(x, y), 72)


def certificate():
    v, g, odd = pair.panel()
    ident = s.eye(5)
    left = g.inv() * v.T
    layers = [pair.step(odd[j::2]) for j in (1, 0)]
    eq = s.Matrix.vstack(
        *(
            s.kronecker_product(u, ident) - s.kronecker_product(ident, u.T)
            for u in layers
        )
    )
    rank = DomainMatrix.from_Matrix(eq).rank()
    assert rank == 23
    (raw, den), (z, n), _ = ensembles()
    assert raw.T * raw == raw.T * v * left * raw
    assert raw * raw.T / den == v * left / 5
    assert v * left * z == z and z.dot(z) == n
    for u, phase in zip(layers, (-s.I, -1), strict=True):
        assert pair.canon(u * left * z) == phase * left * z
    return 25 - rank


def read(cols, den):
    """One aligned terminal basis, all six names recorded. No earlier measurement."""
    weight = [cols.row(i).dot(cols.row(i)) for i in range(len(pair.WORDS))]
    assert sum(weight) == den

    def equal(i, j):
        return (
            sum(
                (p for p, w in zip(weight, pair.WORDS, strict=True) if w[i] == w[j]),
                s.S.Zero,
            )
            / den
        )

    a = [equal(i, i + 1) for i in range(5)]
    p = [1 - 2 * x for x in a]

    def determinant(start):
        return 1 - R(4, 3) * sum(
            equal(i, j) for i, j in combinations(range(start, start + 3), 2)
        )

    return dict(
        equal=a,
        determinant=[determinant(k) for k in range(4)],
        odd=p,
        instantaneous_matching_sums=[sum(p[1::2]), sum(p[::2])],
    )


def at(p, mark=False):
    uniform, ray, marked = ensembles()
    first = read(*uniform)
    rest = read(*(marked if mark else ray))
    return {
        k: [
            str(a * 5 * p + b * (1 - 5 * p))
            for a, b in zip(first[k], rest[k], strict=True)
        ]
        for k in first
    }


def report():
    return dict(
        chart=pair.six_radii.chart(),
        commutant_dimension=certificate(),
        balanced=at(R(1, 17)),
        nearby=at(R(1, 9)),
        marked=at(R(1, 17), True),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
