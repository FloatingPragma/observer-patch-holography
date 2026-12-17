"""Independent verification of the volume and moment comparison."""

import json
from math import pi

import numpy as np
import pytest
import sympy as sy

from . import rail_volume as v
from .test_motion import same, saved
from .test_rail_motion import alternate


def test_receipt():
    same(json.loads(json.dumps(v.make())), saved("rail_volume"))


def test_forward_and_independent_gates():
    a = saved("rail_signals")
    b = saved("rail_products")
    r = saved("rail_volume")
    U = alternate()
    for name, obs in r["results"].items():
        counts = np.array(obs["counts"])
        for t, total in enumerate(counts):
            assert (
                max(
                    abs(
                        total / b["shots"]
                        - abs(np.linalg.matrix_power(U, t)[:, 0]) ** 2
                    )
                )
                < r["frequency_error"]
            )
        for h in ["P", "Q"] if name == "together" else [name]:
            gain = [18, 162, 1458]
            raw = np.rint(np.array(a["panels"][h]["held"]) * gain / a["den"]).astype(
                int
            )
            assert raw.tolist() == r["coded"][h]["readings"]
            D = v.design(raw[:, 1:], b["powers"])
            if name == "together":
                assert sy.Matrix(counts.tolist()) * D[:, :6] == sy.Matrix(
                    b["panels"][h]["matched"]
                )
            else:
                assert sy.Matrix(counts.tolist()) * D == sy.Matrix(
                    b["panels"][h]["sums"]
                )


def test_cubic_ambiguity_and_corruption():
    b = saved("rail_products")
    for h, obs in saved("rail_volume")["coded"].items():
        D = v.design(np.array(obs["readings"])[:, 1:], b["powers"])
        p = obs["equal_cubics"]
        w = sy.Matrix(p["signed_weights"])
        assert w.T * D[:, :10] == sy.zeros(1, 10)
        assert sum(w[7:]) / p["total_each"] > 0.04
        assert w.T * D[:, 10:] != sy.zeros(1, 5)
        rows = b["panels"][h]["sums"]
        with pytest.raises(ValueError):
            v.invert(D[:, :10], rows)
        rows[3][1] += 1
        with pytest.raises(ValueError):
            v.invert(D, rows)


def test_directional_means_and_reflection():
    r = saved("rail_volume")
    X = np.array(saved("rail_motion")["survey"]["canonical"])
    E = r["free"]["energy"]
    S = np.array(r["free"]["rows"])
    K = np.arange(1, 4) * E / 4
    z = np.sqrt(E**2 - K**2)
    f = np.exp(1j * (X[:, [0]] * K + X[:, [2]] * z))
    b = np.exp(1j * (X[:, [0]] * K - X[:, [2]] * z))
    Y = np.hstack([(f + b) / 2, ((f - b) / (2j * z))[:, :2]])
    np.testing.assert_allclose(Y, S[:, 1::2] + 1j * S[:, 2::2], atol=2e-14)
    assert abs(2 * pi / X[1, 0] / 7 - K[0]) < 1e-13
    assert np.linalg.matrix_rank(S[:, :7]) == 7 and np.linalg.matrix_rank(S) == 11
    assert np.linalg.norm(np.linalg.inv(S), 2) < 6
    flip = X.copy()
    flip[7:, 2] *= -1
    _, R = v.shell(flip)
    np.testing.assert_array_equal(R[:, :7], S[:, :7])
    np.testing.assert_array_equal(R[:, 7:], -S[:, 7:])


def test_two_channel_prediction_with_unknown_gain_and_tilt():
    r = saved("rail_volume")
    d = r["free"]["tilted"]
    s = np.array([0, 1, 2, 3, 4, 5, 6, 1, 2, 4, 5])
    c = 1 / np.sqrt(5)
    M = np.array([[2 + 3j, 0.2], [0.3j, 0.4 - 0.8j]])
    for item in d["tests"]:
        n = item["n"]
        q = r["free"]["energy"] * np.sqrt(1 - (n / 4) ** 2)
        assert abs(item["q"][0] - q) < 1e-12
        beta = 2 * np.pi * n / 7
        height = np.array(d["z"])
        B = np.column_stack([np.cos(q * height), np.sin(q * height) / q])
        Y = np.exp(1j * s[:, None] * beta) * (B @ M.T)
        R = Y * np.exp(-1j * s[:, None] * beta)
        rj = (R[7] + R[0]) / R[1]
        np.testing.assert_allclose(rj, item["JA"][0], atol=1e-13)
        np.testing.assert_allclose(np.arccos(rj / 2) / c, q, atol=1e-13)
        for k in (8, 9):
            np.testing.assert_allclose(
                R[k], np.array(item["K_from_GA"])[:, 0] @ R[:2], atol=1e-13
            )
        assert np.linalg.norm(Y[2] + Y[4] - 2 * Y[3]) > 0.1
    assert (
        0.123
        < d["minimum_singular_lower"]
        < np.linalg.svd(d["rows"], compute_uv=False)[-1]
    )
    for name in r["results"].values():
        f = np.array(name["counts"]) / r["shots"]
        np.testing.assert_allclose(
            np.linalg.solve(np.array(d["rows"]).T, np.array(name["tilted"]).T).T,
            f,
            atol=1e-13,
        )


def test_projected_displacements_and_signed_alternatives():
    r = saved("rail_volume")
    X = np.array(saved("rail_motion")["survey"]["canonical"])
    axis = np.array(r["free"]["tilted"]["normal"])
    for i, j in ((2, 8), (4, 9)):
        np.testing.assert_allclose(X[j] - X[i], -axis, atol=1e-13)
    F = np.array(r["coded"]["Q"]["readings"])
    steps = (F[8] - F[2]) + (F[9] - F[4])
    np.testing.assert_equal(steps, 0)
    T = np.array(r["free"]["tilted"]["rows"])
    for n, parts in enumerate(r["reflection"]["predicted_DL_over_BK"], 1):
        Z = T[:, 2 * n - 1] + 1j * T[:, 2 * n]
        assert abs((Z[9] - Z[4]) / (Z[8] - Z[2]) - complex(*parts)) < 1e-13
        assert abs(complex(*parts) + 1) > 0.4
    # Five distinct pairs are lost by the centred even products.
    q = F[:, 1:] - F[3, 1:]
    mon = v.design(q, [(a, b) for a, b in r["powers"] if (a + b) % 2 == 0])
    assert mon.rank() == len({tuple(row) for row in mon.tolist()}) == 6
