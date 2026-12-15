"""Independent Ricci input, sign, mixed stress and unresolved variations."""

import json
from itertools import product

from sympy import Matrix, Rational as Q, diag, sign, symbols

from . import diamond_frames as d


def probes(ric):
    g = d.METRIC
    scalar = (g * ric).trace()
    rows = Matrix(
        [(-scalar + 6 * Matrix(u).dot(ric * Matrix(u))) / 180 for u in d.FRAMES]
    )
    return rows, d.pack(ric - scalar * g / 2)


def test_full_rank_and_holdout():
    g = d.METRIC
    for u in [*d.FRAMES, d.REVERSE]:
        assert u[0] > 0 and Matrix(u).dot(g * Matrix(u)) == -1
    assert d.design(d.FRAMES).rank() == 10
    for i, j in d.ENTRIES:
        ric = Matrix.zeros(4, 4)
        ric[i, j] = ric[j, i] = 1
        rows, expected = probes(ric)
        assert d.decode(rows) == expected
        held = rows[7] - Q(27, 10) * (rows[1] - rows[2] + rows[3] - rows[4])
        v = Matrix(d.REVERSE)
        assert held == (-(g * ric).trace() + 6 * v.dot(ric * v)) / 180
        if (i, j) == (2, 3):
            assert rows[:9] == [0] * 9 and rows[9] != 0


def test_units_and_missing_trace():
    rows, expected = probes(3 * d.METRIC)
    assert set(rows) == {-Q(1, 6)}
    assert expected == -3 * d.pack(d.METRIC)
    report = json.loads(d.OUT.read_bytes())
    assert report == d.report()
    # Half-unit m in an orthonormal frame, canonical radiation per kappa.
    radiation = diag(3, 1, 1, 1) / 48
    signal, stress = probes(radiation)
    assert signal == Matrix([Q(v) for v in report["radiation_per_coupling"]])
    assert d.decode(signal) == stress
    # A common additive offset fools every difference between frames.
    assert d.decode(signal + rows) == stress + expected
    # In the homogeneous Weyl ansatz, x=f' and y=m f'' are independent.
    x, y = symbols("x y")
    homogeneous, _ = probes(diag(3 * y - 6 * x, *([6 * x - y] * 3)))
    for value, u in zip(homogeneous, d.FRAMES, strict=True):
        assert (15 * value - ((u[0] ** 2 + 1) * y - 5 * x)).expand() == 0


def test_sharp_budget():
    # The sign of each row gives a maximizing corner of the error box.
    matrix = d.decode(Matrix.eye(10)[:, 0])
    transfer = Matrix.hstack(
        matrix, *[d.decode(Matrix.eye(10)[:, j]) for j in range(1, 10)]
    )
    for i, expected in enumerate(d.report()["component_error_factors"]):
        corner = Matrix([sign(v) for v in transfer.row(i)])
        assert d.decode(corner)[i] == Q(expected) == sum(map(abs, transfer.row(i)))
    tau = Q(1, 7)
    for a, b, c, f in product((-1, 1), repeat=4):
        full = 5 + tau**2 + tau**4 * a + b
        half = 5 + (tau / 2) ** 2 + (tau / 2) ** 4 * c + f
        assert (
            abs(d.coefficient(full, half, tau) - 1)
            <= 8 / (3 * tau**2) + 17 * tau**2 / 12
        )
