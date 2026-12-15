"""Full colour operators, independent determinant readings and fixed-volume bounds."""

import json
import sympy as s

from . import steady_dual as m

R = m.R
pair = m.h.m


def test_both_visits_and_conserved_scores():
    v, g, a, b, (ref, y, w, x) = m.states()
    assert s.expand(s.trace(y * y)) == R(6435, 512) < 16
    assert s.expand(s.trace(w * w)) == R(18307, 2450) < 9
    assert 4 * m.TMAX + 3 * m.UMAX < R(1, 17)
    left = g.inv() * v.T
    odd = pair.panel()[2]

    def adj(mat):
        return pair.canon(g.inv() * mat.H * g)

    def mean(op, rho):
        return s.expand(s.trace(op * rho))

    for r in (y, w, x):
        assert adj(r) == r and r.trace() == 0
    for start, dm, di, dd in [
        (ref, R(9, 17), R(15, 17), R(1, 17)),
        (y, R(3, 32), -R(3, 16), 1),
        (w, -R(1, 2), 1, 0),
        (x, 0, 0, -R(7, 9)),
    ]:
        o = R(9, 17) * start.trace()
        assert 2 * dm + 2 * o + di == 3 * start.trace()
        expected = m.word_moments(v, g, start)
        assert expected[1][0] == dd
        r = start
        for parity, u in ((1, a), (0, b)):
            assert m.word_moments(v, g, r) == expected
            assert [mean(op, r) for op in odd] == [o, dm, di, dm, o]
            cost = 2 * (odd[0] + odd[4])
            for j in range(1, 5):
                active = j if j % 2 == parity else j - 1
                turn = pair.step([odd[active]])
                cost += odd[active] + 2 * adj(turn) * odd[2 * j - 1 - active] * turn
            assert mean(cost, r) == R(156, 17) * start.trace()
            for face, d in zip(m.FACES, expected[1], strict=True):
                raw = left * pair.initial(face)
                assert mean(raw * raw.T * g / 36, r) == d
            r = pair.canon(u * r * adj(u))
        assert r == start


def test_fixed_determinant_face_and_whole():
    data = json.loads(m.OUT.read_bytes())
    assert m.report() == data
    g = m.G0
    t, u = m.DIAL, m.SHIFT
    h = s.Matrix(data["gram_slope"]).applyfunc(R)
    j = s.Matrix(data["gram_correction"]).applyfunc(R)
    assert h.trace() == 0 and j.trace() == R(24, 35)
    assert R(data["held_pressure_trace_slope"]) == -R(1, 10)
    gram = g * s.eye(3) + t * h + u * j
    for k in (1, 2, 3):
        assert m.floor(gram[:k, :k].det()) > 0
    poly = s.expand(gram.det() - g**3)
    assert m.floor(s.diff(poly, u)) > R(149, 1000)
    assert m.floor(poly.subs(u, m.UMAX)) > R(1, 10000)
    assert m.floor(s.cancel(-poly.subs(u, 0) / t**2)) > 0
    u2 = -s.diff(poly, t, 2).subs({t: 0, u: 0}) / s.diff(poly, u).subs({t: 0, u: 0})
    rates, correct = map(
        lambda k: list(map(R, data[k])), ("face_slopes", "correction_slopes")
    )
    assert rates == [1, -R(7, 8), R(5, 8), -R(3, 4)] and sum(rates) == 0
    total = 0
    for face, rate, change in zip(m.FACES, rates, correct, strict=True):
        signs = s.diag(*[1 if k in face else -1 for k in range(3)])
        edges = s.Matrix([[-1, 1, 0], [-1, 0, 1]]) * signs
        # Squared area from the two side vectors in the inverse Gram,
        # clearing the exact positive denominator det(G)^2.
        numerator = (edges * gram.adjugate() * edges.T).det() / 4
        d = R(1, 17) + t * rate + u * change
        assert s.expand(numerator - 3 * (1 - d) * gram.det() / 8) == 0
        total += -change * u2 / (4 * g) - rate**2 / (16 * g**2)
    assert total / 4 == R(data["relative_whole_area_second"]) == R(103173, 262144)
    for arm in data["runs"]:
        t0 = R(arm["dial"])
        lo, hi = map(R, arm["shift_interval"])
        assert 0 < lo < hi < m.UMAX and hi - lo < R(1, 10**15)
        assert poly.subs({t: t0, u: lo}) < 0 < poly.subs({t: t0, u: hi})
        for interval, rate in zip(
            arm["determinant_rate_intervals"], rates, strict=True
        ):
            assert all((R(v) - R(1, 17)) * rate * t0 > 0 for v in interval)
