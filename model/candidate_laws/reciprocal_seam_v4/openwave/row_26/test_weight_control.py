"""Independent partial traces, observer settings and recovery checks."""

import json

import sympy as s

from . import weight_control as w
from .test_mirror_sector import marginal


def test_all_eight_full_marginals():
    v, g, links, ref, x = w.source()
    left = g.inv() * v.T
    change = v * x * left
    assert change.conjugate() == -change
    a = w.m.step(links[1::2])
    after = w.m.canon(a * x * g.inv() * a.H * g)
    assert after.conjugate() == -after
    # No assumption of vanishing imaginary parts on a triple.
    r0 = v * ref * left
    r1 = v * after * left
    for c in w.FACES:
        assert marginal(change, c) == s.zeros(27)
        base = marginal(r0, c)
        assert base.trace() == 1 and base * base == base / 17
        assert marginal(r1, c).conjugate() == -marginal(r1, c)
    assert marginal(change, (1, 2, 3)) != s.zeros(27)
    assert marginal(r1, (0, 1, 3)) != s.zeros(27)


def test_price_and_probe():
    v, g, links, ref, x = w.source()
    left = g.inv() * v.T
    real, face, extra, routed = w.operators(v, g)
    for i in range(6):
        assert (
            sum(
                (left * (v - w.m.swap(v, i, j)) / 2 for j in range(6) if i != j),
                s.zeros(5),
            )
            == 3 * w.ID
        )
    assert (real * x).trace() == (face * x).trace() == 0
    assert (extra * x).trace() == -2

    # Extract the actual final common-name coincidences after S12,T23,S12.
    def swap(y, i, j):
        return w.m.swap(y, i, j)

    z = swap(v, 1, 2)
    y = swap((z + s.I * swap(z, 2, 3)) / (1 + s.I), 1, 2)
    keep = y[[k for k, u in enumerate(w.m.WORDS) if u[1] == u[2]], :]
    equal = w.m.canon(g.inv() * keep.H * keep)
    assert equal == (w.ID - routed) / 2
    assert s.expand((equal * x).trace()) == s.Rational(1, 4)
    assert s.expand((equal * ref).trace()) == s.Rational(5, 34)
    # Directly compare the score change with native contact pulls at the next B start.
    a = w.m.step(links[1::2])
    b = w.m.step(links[::2])
    u = a
    total = s.zeros(5)
    for k, weights in enumerate(((2, 0, 2), (1, 1), (1, 2, 1), (1, 1), (2, 0, 2))):
        for c, p in zip(weights, links[k % 2 :: 2], strict=True):
            total += c * g.inv() * u.H * g * p * u
        u = w.m.canon((a if k % 2 else b) * u)
    assert w.m.canon(total) == real + face + extra
    assert s.expand((total * x).trace()) == -2


def test_receipt_and_recurrence():
    receipt = w.report()
    assert receipt == json.loads(w.OUT.read_text())
    for arm in receipt["arms"]:
        t = s.Rational(arm["dial"])
        assert s.Rational(arm["score"]) == s.Rational(156, 17) - 2 * t
        assert s.Rational(arm["next_face_determinants"][0]) == s.Rational(1, 17) - t / 3
    # For steady launches the determinant frequency is the unique value
    # with multiplicity 1 mod 8, including coincidences or zero.
    for d, x, y in ((0, 0, 1), (0, 1, 1), (1, 1, 1), (2, 3, 4), (2, 1, 2)):
        accessible = [d] + [x] * 8 + [y] * 8
        assert {k for k in accessible if accessible.count(k) % 8} == {d}
        full = sorted(accessible + [0] * 10)
        assert sum(full[::2]) - sum(full[1::2]) == d
