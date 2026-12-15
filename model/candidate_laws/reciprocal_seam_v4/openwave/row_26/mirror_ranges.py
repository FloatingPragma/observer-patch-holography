"""Equal-stop comparisons on both steady singlets and a signed port control."""

from itertools import combinations
import json
from pathlib import Path

import sympy as s

from . import three_balance as t

OUT = Path(__file__).with_suffix(".json")
PAIRS = list(combinations(range(6), 2))
PORTS = ((1, 2), (1, 2), (0, 3), (2, 1), (2, 0))


def equalities(prep):
    cols, den = prep
    weight = [cols.row(i).dot(cols.row(i)) for i in range(cols.rows)]
    assert sum(weight) == den
    return s.Matrix(
        [
            sum(p for p, w in zip(weight, t.pair.WORDS, strict=True) if w[i] == w[j])
            / s.Integer(den)
            for i, j in PAIRS
        ]
    )


def signed_ports():
    """First two unit directions as a basis. Remaining two are antipodes."""
    points = s.Matrix([[1, 0], [0, 1], [0, -1], [-1, 0]])
    gram = s.Matrix([[1, 1 / s.sqrt(5)], [1 / s.sqrt(5), 1]])
    edges = s.Matrix.vstack(*[(points[p, :] - points[q, :]) / 2 for p, q in PORTS])
    areas = []
    for k in range(4):
        face = edges[k : k + 2, :]
        areas.append(s.simplify((face * gram * face.T).det() / 4))
    return dict(
        ports=[list(t) for t in PORTS],
        rank=edges.rank(),
        areas_squared=list(map(str, areas)),
    )


def report():
    old = json.loads(t.OUT.read_bytes())
    u, z, _ = t.ensembles()
    a, b = equalities(u), equalities(z)
    out = dict(
        holders=old["chart"]["holders"],
        pair_order=[str(i) + str(j) for i, j in PAIRS],
        port_control=signed_ports(),
    )
    for name, n in (("balanced", 17), ("nearby", 9)):
        p = s.Rational(1, n)
        eq = 5 * p * a + (1 - 5 * p) * b
        assert [
            str(e) for (i, j), e in zip(PAIRS, eq, strict=True) if j == i + 1
        ] == old[name]["equal"]
        odds = s.ones(len(PAIRS), 1) - 2 * eq
        u0, v0 = odds[0], odds[4]
        assert all(
            y == (v0 if i + j == 5 else u0)
            for (i, j), y in zip(PAIRS, odds, strict=True)
        )
        out[name] = dict(
            p=str(p),
            equal=list(map(str, eq)),
            ordinary_odd=str(u0),
            mirror_odd=str(v0),
            flat_offset=str(v0 - 2 * u0),
            flat_radius_squared=str((v0 - u0) / 2),
        )
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
