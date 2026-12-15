"""Two launches with identical face marginals and different conserved scores."""

from itertools import combinations, product
import json
from pathlib import Path

import sympy as s

from . import face_score as f

m = f.h.m
OUT = Path(__file__).with_suffix(".json")
ID = s.eye(5)
FACES = sorted(tuple(sorted(c)) for c in product((0, 5), (1, 4), (2, 3)))


def source():
    v, g, links = m.panel()
    left = g.inv() * v.T
    u = [left * m.initial(c) / 6 for c in f.FACES]
    x = u[0]
    y = sum(u, s.zeros(5, 1)) / 2 - x
    z = left * (m.initial((0, 1, 4)) - m.initial((0, 2, 3)))
    basis = s.Matrix.hstack(x, y, z)
    assert basis.T * g * basis == s.diag(1, 1, 48)
    ref = (ID + z * z.T * g / 4) / 17
    change = s.I * (x * y.T - y * x.T) * g
    assert g * change == change.H * g and change.trace() == 0
    assert (
        change**3 == change and (change**2).trace() == 2 and ref * change == change / 17
    )
    return v, g, links, ref, change


def operators(v, g):
    left = g.inv() * v.T
    swaps = {(i, j): left * m.swap(v, i, j) for i, j in combinations(range(6), 2)}
    odd = {k: (ID - y) / 2 for k, y in swaps.items()}

    def twist(i, j, k):
        a = swaps[i, j]
        b = swaps[j, k]
        return s.I * (a * b - b * a)

    outer = m.step([odd[1, 3]])
    routed = m.canon(g.inv() * outer.H * g * odd[1, 2] * outer)
    real = 2 * (odd[0, 1] + odd[4, 5]) + sum(
        (
            odd[i, j]
            for start in range(4)
            for i, j in combinations(range(start, start + 3), 2)
        ),
        s.zeros(5),
    )
    face_terms = (
        -twist(0, 2, 4) + twist(1, 2, 5) - twist(2, 4, 5) + twist(3, 4, 5)
    ) / 2
    unobserved = twist(1, 2, 3)
    assert 4 * routed - 2 * (odd[1, 2] + odd[2, 3]) == unobserved
    return real, face_terms, unobserved, routed


def report():
    v, g, links, ref, x = source()
    _, _, sweep, q, d = f.operators()
    real, face, extra, routed = operators(v, g)
    assert q == real + face + extra
    pre_b = m.step(links[1::2])
    after = m.canon(pre_b * x * g.inv() * pre_b.H * g)
    assert after.conjugate() == -after
    assert m.canon(sweep * x - x * sweep) != s.zeros(5)

    def mean(o, r):
        return s.expand(s.trace(o * r))

    rows = []
    for t in (-s.Rational(1, 17), s.S.Zero, s.Rational(1, 17)):
        r = ref + t * x
        r2 = m.canon(sweep * r * g.inv() * sweep.H * g)
        rows.append(
            dict(
                dial=str(t),
                initial_face_determinants=[str(mean(p, r)) for p in d],
                routed_equal=str((1 - mean(routed, r)) / 2),
                D123=str(mean(extra, r)),
                score=str(mean(q, r)),
                next_face_determinants=[str(mean(p, r2)) for p in d],
            )
        )
    return dict(
        holders=json.loads(f.h.t.OUT.read_bytes())["chart"]["holders"],
        face_order=["".join(map(str, c)) for c in f.FACES],
        tangent_norm_squared=str((x * x).trace()),
        arms=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
