"""Two stops and one repeated question at L. No charge or phase readout."""

from itertools import combinations, permutations, product
from math import cos, hypot, pi, sin

import numpy as np
from flint import arb, ctx

from . import blind_line as b

CENTRES = ("0.249998135833", "0.437474606916", "0.124999999993")


def rates(first, other, line=(0, 1, 2)):
    left, c, r = line
    sec = b.law.Sector([(c, left), (c, r)], {left: first, c: other, r: 0}, (0, 0))
    words = [tuple(w[sec.owners.index(h)] for h in line) for w in sec.words]
    launch = [words.index(w) for w in ((first, other, 0), (first, 0, other))]
    assert [sec.fluxes[i] for i in launch] == [(0, 0), (0, -b.law.Q[other])]
    empty = np.array([w[0] == 0 for w in words])
    u = np.column_stack([sec.evolve(2, v) for v in np.eye(len(words))])
    v = u[:, launch]

    def hit(z):
        return np.sum(abs(z[empty]) ** 2) / 2

    return np.array([hit(v), hit(u @ v), hit(u @ (empty[:, None] * v))])


def test_receipts_and_control():
    cases = list(b.cases())
    assert len(cases) == 3
    for case in cases:
        accepted = {(w, e): z for (g, w, e), z in b.forecast(*case).items() if all(g)}
        k = next(w[1] for w, _ in accepted if w[1])
        assert set(accepted) == {((1, k, 0), (0, 0)), ((1, 0, k), (0, -1))}
        assert len(set(accepted.values())) == 1
        x = rates(1, k, case[0])
        np.testing.assert_allclose(x, np.array(CENTRES, float), atol=5e-13, rtol=0)
    rival = rates(1, 4)
    assert np.max(abs(x[:2] - rival[:2])) < 1e-14
    assert x[2] - rival[2] > 4.66e-7


def test_all_age_control_on_each_generator():
    # Rename V <-> first and multiply by word parity. Each active swap
    # anticommutes with this change. The two electric costs sum to two.
    def parity(seq):
        return (-1) ** sum(a > c for a, c in combinations(seq, 2))

    for w in permutations(range(3)):
        renamed = tuple((1, 0, 2)[i] for i in w)
        left, _, right = w
        cost = (left == 0) + (right != 0)
        for q in (1, -3):
            rival = (renamed[0] != 1) * q**2 + (renamed[2] == 1) * q**2
            assert cost * q**2 + rival == 2 * q**2
        for i in (0, 2):
            v = list(w)
            v[1], v[i] = v[i], v[1]
            assert parity(w) == -parity(v)


def test_inversion_inputs_for_all_sharp_singles():
    g = pi / 4

    def hop(t):
        w = hypot(g, t / 216)
        return (g * sin(w) / w) ** 2

    for i, j in product(range(1, 6), repeat=2):
        a, d = b.law.Q[i], b.law.Q[j]
        p = hop(a * a)
        one, two, joint = rates(i, j)
        assert abs(2 * one - p) < 1e-14
        residual = hop(a * a - d * d) * (p - hop(d * d - 2 * a * d))
        assert abs(joint - one * (1 - p + residual)) < 1e-14
        if a != d:
            delta = abs((d * d - 2 * a * d) ** 2 - a**4)
            assert delta and a**4 <= 3 * delta
            for left, _, right in permutations((a, d, 0)):
                assert ((a - left) ** 2 + right**2) ** 2 <= 20 * delta
            continue
        x = a * a / 216
        w = hypot(g, x)
        z = complex(cos(w), x * sin(w) / w) * np.exp(3j * x)
        gamma = cos(g) * z.real + (i == j) * sin(g) * z.imag
        assert abs(2 * two - 1 + (1 - p) * (1 - p + p * p - 2 * p * gamma)) < 1e-14


def test_interval_brackets():
    with ctx.workprec(128):
        one, two, joint = (arb(x, "5.01e-10") for x in CENTRES)
        p = 2 * one
        assert abs(joint - one * (1 - p)) < arb("1.1e-9")
        assert p * (3 * p * p - 6 * p + 4) / 2 - two > arb("0.000024")
        target = (1 - p + p * p - (1 - 2 * two) / (1 - p)) / (2 * p)
        for i, chi in enumerate(("0.009257", "0.009261")):
            x = arb(chi) / 2
            for j, g in enumerate(map(arb, ("0.78539815", "0.78539818"))):
                w = (g * g + x * x).sqrt()
                assert (-1) ** j * (p - (g * w.sin() / w) ** 2) > 0
                gamma = g.cos() * (
                    w.cos() * (3 * x).cos() - x * w.sin() / w * (3 * x).sin()
                )
                assert (-1) ** i * (gamma - target) > 0
