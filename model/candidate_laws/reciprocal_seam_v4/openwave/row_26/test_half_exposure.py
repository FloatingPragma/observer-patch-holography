"""Exact ordered score, native derivative, half invisibility and one-holder control."""

import json

import sympy as s

from . import half_exposure as e


m = e.m


def test_operator_and_variation():
    _, g, p = m.panel()

    def adj(u):
        return m.canon(g.inv() * u.H * g)

    def q(j, parity):
        if j == 0 or j == 5:
            return 2 * p[0 if j == 0 else -1]
        a = j if j % 2 == parity else j - 1
        b = 2 * j - 1 - a
        t = m.step([p[a]])
        return m.canon(p[a] + 2 * adj(t) * p[b] * t)

    rows = e.series()
    prefix = e.ID
    before, after = [], []
    for k in range(5):
        at = [m.canon(adj(prefix) * q(j, k % 2) * prefix) for j in range(6)]
        if k == 0:
            total = sum(at, s.zeros(5))
        assert m.canon(sum(at, s.zeros(5)) - total) == s.zeros(5)
        if k == 2:
            before = at
        if k == 3:
            after = at
        prefix = m.canon(m.step(p[k % 2 :: 2]) * prefix)
    for j in range(6):
        weights = e.profile(*e.ID[min(j, 5 - j), :3])
        if j >= 3:
            weights = [row[::-1] for row in weights]
        expected = m.canon((before[j] + after[j]) / 2)
        assert e.combine(rows, weights) == expected
    assert before[1] != after[1] and before[1] + before[2] == after[1] + after[2]
    # Differentiate the product directly, in units of pi/2.
    u, du = e.ID, s.zeros(5)
    for k, weights in enumerate(e.profile(1, 1, 1)):
        for link, c in zip(p[k % 2 :: 2], weights, strict=True):
            turn = m.step([link])
            du = m.canon(turn * (du - s.I * c * link * u))
            u = m.canon(turn * u)
    assert m.canon(s.I * adj(u) * du) == sum(before[:3], s.zeros(5))


def test_profile_and_sharpness():
    receipt = e.report()
    assert receipt == json.loads(e.OUT.read_text())
    assert receipt["rank_with_identity"] == 14
    b = (s.Rational(13, 6), s.Rational(11, 6), 0)
    a = (0, s.Rational(1, 3), s.Rational(5, 3))
    clocks = s.Matrix([b, a, (1, 1, 2), a, b]).row_join(s.zeros(5, 3))
    assert s.ones(1, 5) * clocks == s.Matrix([[s.Rational(16, 3)] * 3 + [0] * 3])
    for k, weights in enumerate(e.profile(1, 1, 1)):
        assert (
            tuple((clocks[k, i] + clocks[k, i + 1]) / 2 for i in range(k % 2, 5, 2))
            == weights
        )
    assert e.profile(0, 1, 1)[2][0] == -1


def test_blind_half_and_single_repeat():
    ref, x, _ = e.preparation()
    v, g, p = m.panel()
    left = g.inv() * v.T
    a = m.step(p[1::2])
    # Tracing out the opposite triple by matching its full words.
    for r in (x, m.canon(a * x * g.inv() * a.H * g)):
        for part in (0, 3):
            sums = {}
            for i, w in enumerate(m.WORDS):
                for j, y in enumerate(m.WORDS):
                    if w[3 - part : 6 - part] != y[3 - part : 6 - part]:
                        continue
                    key = w[part : part + 3], y[part : part + 3]
                    sums[key] = sums.get(key, s.zeros(5)) + left[:, j] * v[i, :]
            assert all(s.expand((r * z).trace()) == 0 for z in sums.values())
        assert [s.expand((r * o).trace()) for o in p] == [0, 0, 1, 0, 0]

    # On the full 90 words project site 2, exchange and project site 2 again.
    def repeat(c, d):
        effect = s.zeros(5)
        for letter in (1, 2, 3):
            rows = [k for k, w in enumerate(m.WORDS) if w[2] == letter]
            w = s.zeros(len(m.WORDS), 5)
            for i in rows:
                w[i, :] = v[i, :]
            y = (c * w + s.I * d * m.swap(w, 2, 3))[rows, :]
            effect += y.H * y
        return m.canon(g.inv() * effect)

    native = repeat(s.sqrt(2) / 2, s.sqrt(2) / 2)
    assert native == (3 * e.ID - p[2]) / 4
    assert s.expand((native * ref).trace()) == s.Rational(9, 17)
    assert s.expand((native * x).trace()) == -s.Rational(1, 4)
    assert repeat(s.sqrt(3) / 2, s.Rational(1, 2)) == (e.ID + native) / 2
    assert repeat(-s.sqrt(2) / 2, s.sqrt(2) / 2) == native
