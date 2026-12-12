"""Check the full reader algebra, booked comparisons and detector thresholds."""

from fractions import Fraction as Q
import json
import math
from sympy import Matrix, SparseMatrix, eye, zeros

from . import read


def saved():
    return json.loads((read.HERE / "record.json").read_bytes())


def test_replay():
    assert read.record() == saved()
    assert saved()["catalogue"] == {
        "pairs": 1189,
        "independent": 1175,
        "active": 233,
        "active_rank": 232,
        "by_eigenvalue": {"6": 90, "7": 1099},
    }


def test_field_algebra():
    # Pull every available linear quadrature against both generators.
    # A patch boundary has no generator support on missing faces.
    chart, C, A = read.pump.chart()
    n, k = C.shape
    u = eye(k)[:, 0] - eye(k)[:, 1]
    d = C * u
    assert all(not x or j >= 0 for x, j in zip(d, chart["right"], strict=True))
    J = SparseMatrix(zeros(n).row_join(C).col_join((-C.T).row_join(zeros(k))))
    X = (d / 12).col_join(zeros(k, 1))
    Y = zeros(n, 1).col_join(u / 2)
    assert (18 * X.T * J * Y)[0, 0] == 9
    generators = (-Y / 9).row_join(X / 9)
    plane = d.col_join(zeros(k, 1)).row_join(zeros(n, 1).col_join(u))
    assert -18 * J * generators == plane
    record = saved()
    for i, (a, _, _, b, *_) in enumerate(chart["taps"]):
        marked = any(e[:2] == [a, b] for e in record["supported_seams"])
        assert marked == bool(plane[i, 0])
    for i, face in enumerate(chart["ids"]):
        assert bool(plane[n + i, 1]) == (face in record["supported_fluxes"])
    # Independent factorization as kick then drift, on all columns at once.
    M = eye(n + k)
    M[n:, :n] = -C.T / 3
    M[:n, :] += C * A.inv() * M[n:, :] / 3
    M = SparseMatrix(M)
    m = Matrix([[Q(1, 3), Q(1, 3)], [-2, 1]])
    assert M * J * M.T == J
    assert M * plane == plane * m and m.det() == 1
    # Displacement exponents pull back by the inverse map.
    assert M.T * generators * m == generators


def test_payment_and_access():
    s = saved()
    assert s["common_outside_ledger"] == ["0", "20216", "20216", "722"]
    assert s["common_inward"] == ["0", "722", "0"]
    for arm in ["on", "off"]:
        assert s[arm]["inside"] + 722 == s[arm]["stored"]
    assert s["on"]["stored"] - s["off"]["stored"] == 722
    assert sum(Q(t["weight"]) for t in s["ticket_displacements"]) == 1
    initial_zero = Q()
    for t in s["ticket_displacements"]:
        x, y = map(Q, t["initial"])
        assert y * y - 2 * x * y + 6 * x * x == 18 * 722
        if not x:
            initial_zero += Q(t["weight"])
        assert Q(t["first_inside"]) == (x + y) / 3
        assert abs(Q(t["first_inside"])) >= 2 * s["inside"]["threshold"]
    assert initial_zero == Q(9, 20)
    v = s["inside"]["variance_below"]
    assert 2 * math.exp(-(s["inside"]["threshold"] ** 2) / (2 * v)) < float(
        Q(s["inside"]["conditional_error_below"])
    )


def test_both_exterior_signs_and_visible_control():
    s = saved()
    assert [Q(t["off"]) for t in s["asked"]["readings"]] == [-Q(8, 9), Q(8, 9)]
    assert all(t["on"] == t["off"] for t in s["asked"]["readings"])
    chart, C, A = read.pump.chart()
    w = s["outside_control"]
    e = C[:, [0, 1, 3]] * Matrix(w["circuit_multipliers"])
    assert e.dot(e) == s["on"]["stored"] * 36
    for i, r in zip([29, 33], w["first_outside"], strict=True):
        assert (chart["taps"][i][0], chart["taps"][i][3]) == tuple(r["edge"])
        assert e[i] == 0
        assert -(C[i, :] * A.inv() * C.T * e)[0] / 9 == Q(r["first"]) == Q(274, 171)
