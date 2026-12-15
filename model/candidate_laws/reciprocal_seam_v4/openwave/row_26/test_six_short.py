"""Exact minimum horizon, forecast and bounded-error controls for pair rates."""

from sympy import Matrix, Rational, ones, sign, zeros

from . import six_short as r, six_way as s


def test_horizon():
    targets = s.steady()[[0, 3], :]
    table = zeros(0, 15)
    for stop, rank in enumerate((0, 0, 1, 6, 11, 14)):
        table = table.col_join(r.matches(stop))
        assert table.to_DM().rank() == rank
        assert table.col_join(targets).to_DM().rank() == rank + 2 * (stop < 5)
        if stop == 4:
            witness = Matrix([1] * 6 + [0] * 9)
            assert (table * witness).is_zero_matrix
            o, q = targets * witness
            assert o < 0 < q
    assert table.nullspace() == [ones(15, 1)]
    assert r.matches(5).to_DM().rank() == 12
    assert r.matches(5).col_join(targets).to_DM().rank() == 14


def test_launch_histogram_and_one_later_stop():
    targets = s.steady()[[0, 3], :]
    g = s.gram(2)
    assert g.to_DM().rank() == 10
    assert g.col_join(r.matches(2)).to_DM().rank() == 11
    assert g.col_join(r.matches(2)).col_join(targets).to_DM().rank() == 13
    hybrid = g.col_join(r.matches(3))
    assert hybrid.to_DM().rank() == 15
    inverse = (hybrid.T * hybrid).inv(method="DM") * hybrid.T
    assert (inverse * hybrid).is_Identity


def test_two_stops_and_errors():
    m = r.matches(3).col_join(r.matches(5))
    d = r.decoder()
    assert m.to_DM().rank() == 14 and d * m == s.steady()[[0, 3], :]
    for t, cap in enumerate((424, 7489)):
        gain = sum(map(abs, d.row(t)))
        assert cap - 1 < 1000 * gain < cap
        # Dual witness. Unit response on the selected rows, at most unit
        # response on all 30. Thus no smaller absolute row sum is possible.
        active = [j for j, weight in enumerate(d.row(t)) if weight]
        signs = d[t, active].T.applyfunc(sign)
        x = m[active, :].gauss_jordan_solve(signs)[0]
        x = x.subs(dict.fromkeys(x.free_symbols, 0))
        assert max(map(abs, m * x)) == 1
        assert (d.row(t) * m * x)[0] == gain
        key = ("fixed_score", "fixed_pressure")[t]
        response = (d.row(t) * m * s.controls()[key])[0] / 2048
        assert response > 4 * Rational(3, 10**7) * gain
