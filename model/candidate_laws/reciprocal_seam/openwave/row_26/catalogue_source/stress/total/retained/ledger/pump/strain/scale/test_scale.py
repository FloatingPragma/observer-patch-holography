from fractions import Fraction as Q
import json
from sympy import eye, ones, Matrix, diag

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.strain.scale import (
    read as r,
)


def test_all_orders():
    doc = r.run()
    assert doc == json.loads((r.HERE / "readings.json").read_text())
    assert len(doc["stations"]) == 5
    assert all(len(z["second_bounds"]) == 4 for z in doc["stations"])
    assert doc["clock_rates"] == ["-1/27", "-1/36"]


def test_extra_faces():
    # Add a possible shared return to the unused side of every open row.
    # Check the sign on two algebraic extensions without treating either
    # as the true unmeasured chart.
    p, C, A = r.pump.chart()
    unknown = Matrix([-int(sum(C[i, :])) for i in range(C.rows)])
    for size in [100, 1000]:
        col = C.row_join(unknown)
        inv = diag(A, size).inv()
        for i, t in {**r.TAPS, 21: 40}.items():
            for n in [0, 1]:
                e = 4 * eye(C.rows)[:, t] + n * C[:, i]
                b = Matrix.zeros(col.cols, 1)
                for j in range(1, n + 2):
                    b -= inv * col.T * e / 3
                    e += col * b / 3
                    for f, k in {**r.TAPS, 21: 40}.items():
                        if f == i:
                            continue
                        if not n:
                            assert e[k] == -Q(4, 171)
                        elif j == 1:
                            assert e[k] == 0
                        elif i == 3:
                            assert e[k] == Q(2, 1539)
                        else:
                            assert e[k] <= -Q(2, 1539)


def test_shape():
    g = r.grid(ones(5) - eye(5))
    assert g[:3, :3].det() == Q(1, 2)
    assert (4 * g).det() == 80
    assert all(2 - Q(1, i) - Q(1, 5 - i) <= Q(7, 6) for i in range(1, 5))
    assert 7 * 113**2 < 12 * 87**2


def test_six():
    doc = r.run(six=True)
    assert doc == json.loads((r.HERE / "six.json").read_text())
    assert len(doc["stations"]) == 6
    assert all(len(z["second_bounds"]) == 5 for z in doc["stations"])
    assert doc["stations"][-1]["endpoints"] == [1578, 1589]
    # A round three-sphere admits five equal distances but not six.
    assert (5 * eye(5) - ones(5)).rank() == 4
    assert (6 * eye(6) - ones(6)).rank() == 5
    assert all(2 - Q(1, i) - Q(1, 6 - i) <= Q(4, 3) for i in range(1, 6))
