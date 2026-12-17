"""Physical controls and independent arithmetic on the two local records."""

import json

import numpy as np
import pytest
import sympy as s

from . import rail_glue as g


def data():
    return json.loads((g.HERE / "rail_glue.json").read_bytes())


def test_calibration_and_held_contact():
    d = data()
    for team in d["teams"].values():
        raw, _, _ = g.read(team["trits"])
        star = team["calibration_star"]
        frozen = g.transport({k: v for k, v in raw.items() if star in k}, star)
        assert np.linalg.matrix_rank(frozen - np.eye(12), tol=1e-10) == 1
        for k, v in raw.items():
            np.testing.assert_allclose(v @ frozen, -raw[k[::-1]], atol=1e-12)
    # Flip the two signed outcomes at a held K tap, retaining the hit rate.
    broken = d["teams"]["west"]
    for row in broken["trits"]["KM"]:
        row[1], row[2] = row[2], row[1]
    with pytest.raises(AssertionError):
        g.local(broken)


def test_exact_reflection():
    d = data()
    trits = d["teams"]["west"]["trits"]
    # Independent signed symbol rule on the separated finite records.
    c = s.sqrt(5) / 5

    def row(edge):
        V = []
        for _, a, b, m in trits[edge]:
            z = a - b
            V.append(s.sign(z) * (1 if 2 * abs(z) > a + b + m else c) / 2)
        return s.Matrix(V)

    x, y, z, t = map(row, ["BA", "BC", "BK", "AJ"])
    A = s.Matrix.hstack(x, y, z)
    assert s.simplify(A.T * A - ((1 + c) * s.eye(3) - c * s.ones(3, 3))) == s.zeros(
        3, 3
    )
    normal = (z + t) / 2
    assert s.simplify(normal.dot(normal) - (1 - c) / 2) == 0
    alpha = -(1 + s.sqrt(5)) / 4
    assert s.simplify(z - normal - alpha * (x + y)) == s.zeros(12, 1)
    assert s.simplify(t.dot(z) + c) == 0
    assert s.simplify(x.dot(normal)) == s.simplify(y.dot(normal)) == 0


def test_alternative_raw_frame_and_cut():
    d = data()
    w, _, X, A = g.local(d["teams"]["west"])
    e, _, Y, B = g.local(d["teams"]["east"])
    for k in d["shared"]:
        np.testing.assert_allclose(X[k], Y[k], atol=1e-12)
    assert np.linalg.norm(A["M"] - B["M"]) > 1
    assert "LM" not in w and "KM" not in e
    assert np.isclose(
        g.d2(A, "JK") - g.d2(g.vector_sum(w, "G", False), "JK"), 2 * (1 - g.C)
    )
    assert len({tuple(row) for row in d["compatible_JKLF"]}) == 8


def test_conditional_extension():
    d = data()
    T = d["conditional_patch"]
    assert T["vertex_count"] == 720 and T["independent_cycles"] == 191
    assert T["planes"] == [359, 361]
    assert T["side_functions_up_to_normal_reversal"] == 2**24
    # Verify the twelve material coordinates using signed integer increments.
    xy = T["holder_coordinates"]
    for e, p, q, _ in d["registration"]:
        a, b = e
        x = np.subtract(xy[b], xy[a])
        assert abs(x).sum() == 1
        assert x.sum() == (1 if p in (0, 2, 8) else -1)
        assert (p in (8, 10)) == (x[-1] != 0)


def test_replay():
    assert g.make() == data()
