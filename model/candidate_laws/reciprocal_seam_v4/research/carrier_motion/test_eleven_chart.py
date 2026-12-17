"""Independent checks for the eleven fixed transfers."""

import json

import sympy as s

from . import eleven_chart as c


def test_faces_and_archive():
    source, homes, panels, field, grad = c.replay()
    assert homes[6:] == [1597177414, 1597177432, 1597177787, 1597177738, 1597177742]
    assert (
        source["manifest_sha256"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    assert grad == c.STARS * field
    assert c.C_STAR * field == s.Matrix([[0, 0, 1, -1, 0, 0, 0, 0, 0, 0]])
    for panel in panels:
        assert c.ONE.row_join(panel).rank() == 7
        assert len({tuple(r) for r in panel[:, :4].tolist()}) == 11


def test_forecast_not_conditioned_on_inner_taps():
    data = json.loads((c.HERE / "eleven_chart.json").read_bytes())
    for key, panel in zip("PQ", c.replay()[2], strict=True):
        assert panel[7:, :] == s.Matrix(data["forecasts"][key]["held_four"])
        blind = panel.copy()
        blind[:, 4] = s.zeros(11, 1)
        assert c.positions(blind) == c.positions(panel)
        assert c.BORDER * panel[:7, :] != panel[7:, :]


def test_solve_quadratics_omitting_each_extra_position():
    _, _, (P, Q), field, _ = c.replay()
    X = P.row_join(Q).row_join(field[:, 1])
    positive = c.design(c.positions(P))
    negative = c.design(c.positions(Q, -1))
    U = ((positive + negative) / 2).applyfunc(s.expand)
    V = ((positive - negative) / (2 * s.sqrt(30))).applyfunc(s.expand)
    # Solve over rational pairs (a,b) representing a+b sqrt(30).
    M = U.row_join(30 * V).col_join(V.row_join(U))
    Y = X.col_join(s.zeros(*X.shape))
    for omit in range(7, 11):
        rows = [i for i in range(22) if i % 11 != omit]
        beta = M[rows, :].inv(method="DM") * Y[rows, :]
        err = M * beta - Y
        assert err[:, :12] == s.zeros(22, 12)
        assert err[omit, 12] == -s.Rational(19, c.W[omit])
        assert err[omit + 11, 12] == 0


def test_projection_and_identifiability():
    _, _, (P, Q), field, _ = c.replay()
    L, d, j = c.base(P)
    old = c.design(L + d * s.ones(1, 3) / 5)
    assert old.rank() == 10 and old.row_join(P).rank() == 11
    assert c.positions(P)[1:6, :] == L[1:6, :]
    assert c.positions(P) == c.positions(Q)
    assert c.positions(P)[0, :] != c.positions(P, -1)[0, :]
    shared = c.ONE.row_join(L).row_join(d).row_join(j)
    assert shared.rank() == 6
    assert shared.row_join(P).rank() == shared.row_join(Q).rank() == 7
    assert shared.row_join(P).row_join(Q).row_join(field[:, 1]).rank() == 9


def test_response_receipt():
    assert c.make() == json.loads((c.HERE / "eleven_chart.json").read_bytes())


def test_arbitrary_sharp_charts_with_two_more_readings():
    _, _, (P, Q), field, _ = c.replay()
    extended = c.ONE.row_join(P).row_join(Q).row_join(field[:, :2])
    assert extended.T.nullspace() == [s.Matrix([0, 0, 0, 0, 1, -3, 1, 0, 0, 0, 1])]
    assert c.design(P[:, :4]).rank() == 11
    B = c.design(c.positions(P))
    # The bound on AB is attained, by the image hyperplane criterion.
    adjusted = field[:, 1] - s.Rational(19, 192) * c.W.T.applyfunc(s.sign)
    assert c.W * adjusted == s.zeros(1, 1)
    assert c.W * B == s.zeros(1, 10)
    assert max(map(abs, field[:, 1] - adjusted)) == s.Rational(19, 192)
