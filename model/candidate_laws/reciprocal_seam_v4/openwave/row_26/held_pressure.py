"""Sweep-steady perturbation invisible to all five active pressures."""

from itertools import combinations
import json
from pathlib import Path

import sympy as s

from . import three_balance as t

OUT = Path(__file__).with_suffix(".json")
m = t.pair


def experiment():
    v, g, links = m.panel()
    eye = s.eye(5)
    left = g.inv() * v.T

    def adj(x):
        return m.canon(g.inv() * x.H * g)

    a, b = m.step(links[1::2]), m.step(links[::2])
    f = m.canon(b * a)
    powers = [eye]
    for u in (f, m.canon(f * f)):
        powers.extend([m.canon((u + adj(u)) / 2), m.canon((u - adj(u)) / (2 * s.I))])

    def projector(w):
        y = left * w
        return y * y.T * g / w.dot(w)

    d = projector(m.initial((0, 1, 2)))
    z = projector(t.ensembles()[1][0])
    ref = (eye + 12 * z) / 17
    table = s.Matrix(
        [[s.expand(s.trace(o * r)) for r in powers] for o in (eye, *links[:3], d)]
    )
    assert table.det() == -s.Rational(35, 64)
    coeff = table[:-1, :].nullspace()[0]
    x = m.canon(sum((c * y for c, y in zip(coeff, powers, strict=True)), s.zeros(5)))
    assert x == adj(x) and x.trace() == 0
    assert m.canon(f * x - x * f) == s.zeros(5)
    assert m.canon(a * x - x * a) != s.zeros(5)
    assert m.canon(a * ref - ref * a) == m.canon(b * ref - ref * b) == s.zeros(5)
    assert s.expand((x * x).trace()) == s.Rational(682, 75) < (s.Rational(54, 17)) ** 2
    return v, g, a, b, ref, x, table, coeff


def report():
    v, g, a, b, ref, x, table, coeff = experiment()
    left = g.inv() * v.T
    pairs = {
        (i, j): left * (v - m.swap(v, i, j)) / 2 for i, j in combinations(range(6), 2)
    }

    def mean(y, r):
        return s.expand((y * r).trace())

    def scores(first):
        for j in range(6):
            if j in (0, 5):
                yield 2 * pairs[(0, 1) if j == 0 else (4, 5)]
                continue
            i = j + 1 if j % 2 == first else j - 1
            p = pairs[tuple(sorted((j, i)))]
            other = pairs[tuple(sorted((j, 2 * j - i)))]
            u = m.step([p])
            yield m.canon(p + 2 * g.inv() * u.H * g * other * u)

    answers = []
    y = x
    for parity, u in [(1, a), (0, b)]:
        odds = [mean(p, y) for p in pairs.values()]
        local = [mean(q, y) for q in scores(parity)]
        assert local == [0] * 6
        answers.append(
            dict(odd_slopes=list(map(str, odds)), score_slopes=list(map(str, local)))
        )
        y = m.canon(u * y * g.inv() * u.H * g)
    assert y == x and answers[0] == answers[1]
    arms = []
    for sign in (-1, 0, 1):
        r = ref + sign * x / 54
        eq = {str(i) + str(j): (1 - mean(p, r)) / 2 for (i, j), p in pairs.items()}
        half = [
            1
            - s.Rational(4, 3)
            * sum(
                eq[str(i) + str(j)] for i, j in combinations(range(start, start + 3), 2)
            )
            for start in (0, 3)
        ]
        assert half[0] == half[1]
        arms.append(
            dict(
                dial=str(s.Rational(sign, 54)),
                equal=list(map(str, eq.values())),
                determinant=str(half[0]),
            )
        )
    return dict(
        holders=json.loads(t.OUT.read_bytes())["chart"]["holders"],
        pair_order=[str(i) + str(j) for i, j in pairs],
        pressure_table=[list(map(str, row)) for row in table.tolist()],
        coefficients=list(map(str, coeff)),
        visits=answers,
        arms=arms,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
