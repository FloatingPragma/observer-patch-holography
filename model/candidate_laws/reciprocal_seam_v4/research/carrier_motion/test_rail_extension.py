"""Independent face recurrence and committed return intervals on the five-layer cut."""

import json

import sympy as sy

from . import rail_extension as ex


def test_forecast_and_direct():
    result = ex.read("rail_extension")
    assert json.loads(json.dumps(ex.make())) == result
    assert len(result["registration"]) == 878
    assert result["face_counts"] == [10, 26, 54, 105, 164, 237]
    assert (
        result["forecast_digest"]
        == "043ef54d3c10cf28f1b57f8914ada12678e84508a3bfa55c88d10cc3883b3074"
    )
    for t, width, cap in [(10, "8/6561", "0.000375"), (11, "328/19683", "0.004941")]:
        r = result["returns"][str(t)]
        assert r["fixed_signs"] == 196 and r["max_radius"] == width
        assert 0 < sy.Rational(r["max_error"]) < sy.Rational(cap)


def test_independent_dual_laplacian():
    result = ex.read("rail_extension")
    cap, reference = ex.prior()
    chart, edges, _ = ex.region(cap, {i: r for i, *r in result["registration"]})
    n = len(chart.area)
    C = sy.zeros(n, 14)
    # Build the signed incidence from scratch and propagate the field,
    # with no background, no pulses and no use of the active projection.
    for j, (a, b) in enumerate(edges):
        C[chart.index[a, b], j] += 1
        C[chart.index[b, a], j] -= 1
    V = sy.MutableSparseMatrix(2 * sy.eye(n))
    for i, boundary in enumerate(chart.boundary):
        for a, b in boundary:
            w = sy.Rational(1, 9 * chart.area[i])
            V[i, i] -= w
            t = chart.index.get((b, a))
            if t is not None:
                V[i, t] += w
    U = sy.SparseMatrix(C).applyfunc(sy.Rational)
    mass = sy.SparseMatrix.diag(*[sy.Rational(1, 9 * m) for m in chart.area])
    X = mass * U
    prev = sy.SparseMatrix.zeros(n, 14)
    for t in range(1, 12):
        expected = (
            reference[t] if t < 10 else ex.decode(result["returns"][str(t)]["table"])
        )
        assert 54 * U.T * X == expected
        if t < 11:
            prev, X = X, V * X - prev
