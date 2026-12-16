"""Exact identifiability of a real symmetric face response on the eleven homes."""

from fractions import Fraction as F
from itertools import combinations_with_replacement
import json

from sympy import Matrix, diag, eye, ones, zeros

from . import face_price as fp

STAR = ("AB", "BC", "AJ", "DE", "EF")


def test_five_pulses_and_invisible_couplings():
    cols = fp.incidence()
    V = Matrix([cols[s] for s in STAR])
    assert V.rank() == 5 and V * ones(6, 1) == zeros(5, 1)
    assert Matrix([cols["BK"]]) == V[0, :] - V[1, :]
    assert Matrix([cols["DL"]]) == V[1, :] - V[3, :]
    assert Matrix([cols["CD"]]) == V[1, :]
    # Every response is a contrast to a matched blank, so offsets cancel.
    current = dict(fp.pulse.launches())
    d = [int(sum(current[s])) for s in STAR]
    assert d == [-3, 3, 1, 4, -1]
    readings = fp.direct()
    gain = [-5, 2, -3, 8, 9]
    gram = zeros(5)
    for i, j in combinations_with_replacement(range(5), 2):
        returned = gain[i] * readings[STAR[j]][STAR[i]]
        own_jump = gain[i] * d[i]
        gram[i, j] = gram[j, i] = -F(returned, own_jump) * F(d[i], d[j])
    # BK's own calibration replaces the AB response to BC. Nine cross terms remain.
    assert gram[0, 0] + gram[1, 1] - 2 * gram[0, 1] == -readings["BK"]["BK"] / 4
    K = diag(*[F(1, 18) if f == 6 else F(1, 9) for f in fp.pulse.FACES])
    assert gram == V * K * V.T
    # Symmetric 6x6 forms have 21 parameters. Six independent null changes.
    one = ones(6, 1)
    blind = [one * a.T + a * one.T for a in eye(6).columnspace()]
    assert Matrix([list(H) for H in blind]).rank() == 6
    assert all(V * H * V.T == zeros(5) for H in blind)
    dual = V.T * (V * V.T).inv()
    assert V * dual == eye(5)  # Any symmetric G lifts to dual * G * dual.T.
    C = Matrix(list(cols.values()))
    recovered = C * dual * gram * dual.T * C.T
    assert (
        recovered == C * (K + ones(6) / 90) * C.T
    )  # Positive, genuinely coupled rival.
    assert len(current) == 91
    for name, j in current.items():
        assert -recovered * Matrix(j.tolist()) == Matrix(list(readings[name].values()))


def test_nine_disjoint_energy_contrasts():
    # Design rank on the 15 symmetric coordinates restricted to zero sum.
    # Divide each individually calibrated self price by chi and jump squared.
    cols = fp.incidence()
    V = Matrix([cols[s] for s in STAR])
    dual = V.T * (V * V.T).inv()
    d = {s: int(sum(j)) for s, j in fp.pulse.launches() if len(s) == 2}

    def row(u):
        return [
            u[i] * u[j] * (1 if i == j else 2)
            for i, j in combinations_with_replacement(range(5), 2)
        ]

    a = {s: Matrix([v]) * dual for s, v in cols.items()}
    design = [row(a[s]) for s in fp.SELECT]
    assert Matrix(design).rank() == 6
    panel = fp.direct()
    for first, second in [
        ("AB", "DE"),
        ("AB", "EF"),
        ("BC", "AJ"),
        ("BC", "DE"),
        ("BC", "EF"),
        ("AJ", "DE"),
        ("AJ", "EF"),
        ("BK", "AJ"),
        ("DL", "EF"),
    ]:
        assert set(first).isdisjoint(second)
        names = sorted((first, second), key=list(cols).index)
        test = panel[" ".join(names)]
        u = sum((d[s] * a[s] for s in names), zeros(1, 5))
        design.append(row(u))
        # Corrected price divided by chi, directly from both booked ends.
        energy = -sum(d[s] * test[s] for s in names)
        x = u * V
        assert energy == sum(
            v * v / (18 if f == 6 else 9)
            for v, f in zip(x, fp.pulse.FACES, strict=True)
        )
    assert Matrix(design).rank() == 15


def test_one_boundary_pilot_and_unknown_exterior():
    faces, data = fp.pulse.field.survey()
    chart = fp.rail_flux.Chart(
        {i: r for i, *r in json.loads(fp.rail_flux.OUT.read_text())["adjacency"]}
    )
    inner = [
        chart.face(x, chart.rows[x][k])
        for f in fp.pulse.FACES
        for x, k in faces["apertures"][f][:1]
    ]
    p, q = (data["panels"][s]["tap"] for s in "PQ")
    assert [chart.face(*z) for z in (p, q)] == [inner[0], inner[2]]
    outer = [chart.face(*z[::-1]) for z in (p, q)]
    assert len(set(inner + outer)) == 8 and [chart.area[i] for i in outer] == [1, 1]
    # Ordered faces 3,5,6,7,8,9,o,p. Last two rows are the actual P and Q darts.
    cols = fp.incidence()
    V = Matrix([cols[s] for s in STAR])
    e = eye(8)
    B = V.row_join(zeros(5, 2)).col_join(e[0, :] - e[6, :]).col_join(e[2, :] - e[7, :])
    K = diag(*[F(1, 9 * chart.area[i]) for i in inner + outer])
    signals = -B * K * B.T
    assert [round(10**6 * z) for z in signals[:5, 5]] == [
        data["panels"]["P"]["pilot"][0][list(cols).index(s)] for s in STAR
    ]
    assert signals[5, 5] == -F(2, 9) and signals[6, 5] == 0  # Q on P is a prediction.
    # Given the old Gram and no inside/outside mixing or o,p cross term.
    W = V.col_join(eye(6)[0, :])
    assert abs(W.det()) == 1
    for H in (K, K + diag(ones(6), zeros(2)) / 90):
        G = B * H * B.T
        a = G[:5, 5]
        # v_AB = e6-e3, hence M33 = M63 - v_AB^T M e3.
        recovered = (
            G[:5, :5].row_join(a).col_join(a.T.row_join(Matrix([[G[6, 5] - a[0]]])))
        )
        assert W.inv() * recovered * W.inv().T == H[:6, :6]
    # If exterior coupling is free, even the full 7x7 response cannot distinguish.
    rival = K + diag(ones(6), -ones(2)) / 90
    assert rival.is_positive_definite and rival[0, 0] != K[0, 0]
    assert -B * rival * B.T == signals
