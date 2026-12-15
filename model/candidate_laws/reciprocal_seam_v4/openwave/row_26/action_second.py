"""Reconstruct a half-guide determinant from joint terminal name comparisons."""

import json
from pathlib import Path

import sympy as s

from . import held_pressure as h

OUT = Path(__file__).with_suffix(".json")
MATCHINGS = ((1, 3), (0, 2, 4))


def moment_rows(g, a, b, odd):
    """Trace rows on the five Hermitian sweep modes, before either visit."""
    f = h.m.canon(b * a)
    basis = [s.eye(5)]
    for u in (f, h.m.canon(f * f)):
        adj = h.m.canon(g.inv() * u.H * g)
        basis.extend([h.m.canon((u + adj) / 2), h.m.canon((u - adj) / (2 * s.I))])
    rows = []
    for edges in MATCHINGS:
        price = sum((odd[j] for j in edges), s.zeros(5))
        rows.append([s.expand(s.trace(price**2 * y)) for y in basis])
    return s.Matrix(rows)


def read(v, g, r):
    """One terminal word distribution. The last measurement is held out."""
    left = g.inv() * v.T
    weights = [s.expand((v[i, :] * r * left[:, i])[0]) for i in range(v.rows)]
    assert sum(weights) == 1 and min(weights) >= 0

    def equal(*pairs):
        return sum(
            t
            for w, t in zip(h.m.WORDS, weights, strict=True)
            if all(w[i] == w[j] for i, j in pairs)
        )

    names = [equal((j, j + 1)) for j in range(5)]
    ea, eb = [equal(*[(j, j + 1) for j in edges]) for edges in MATCHINGS]
    o, m, i, right_m, right_o = [1 - 2 * e for e in names]
    assert m == right_m and o == right_o
    a, b = 2 * m, 2 * o + i
    a2, b2 = 3 * a - 2 + 6 * ea, 5 * b - 6 + 18 * eb
    first = (-37 - 8 * o - 82 * m + 47 * i + 35 * a2) / 36
    second = (-57 - 158 * o + 78 * m - 43 * i + 35 * b2) / 81
    pooled = (-15 + 33 * a - 37 * b - 12 * a2 + 17 * b2) / 27
    e02 = equal((0, 2))
    d = 1 - s.Rational(4, 3) * (names[0] + names[1] + e02)
    return {
        "adjacent_equal": list(map(str, names)),
        "joint_equal": [str(ea), str(eb)],
        "means": [str(a), str(b)],
        "second_moments": [str(a2), str(b2)],
        "variances": [str(a2 - a**2), str(b2 - b**2)],
        "predicted_012": list(map(str, (first, second, pooled))),
        "held_02_equal": str(e02),
        "observed_012": str(d),
    }


def report():
    v, g, a, b, ref, x, table, _ = h.experiment()
    rows = moment_rows(g, a, b, h.m.panel()[2])
    dets = [table[:-1, :].col_join(rows[j, :]).det() for j in range(2)]
    raw = g.inv() * v.T * h.m.initial((0, 1, 2))
    return {
        "chart": h.m.six_radii.chart(),
        "second_moment_rows": [list(map(str, row)) for row in rows.tolist()],
        "replacement_determinants": list(map(str, dets)),
        "held_preparations": {
            str(t): read(v, g, ref + t * x)
            for t in (s.Rational(-1, 54), s.S.Zero, s.Rational(1, 54))
        },
        "outside_sweep_family": read(v, g, raw * raw.T * g / 36),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
