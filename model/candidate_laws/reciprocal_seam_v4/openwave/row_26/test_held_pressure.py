"""Check the detector on the 90 words and price-weighted source on both visits."""

import json

import numpy as np
import sympy as s

from . import held_pressure as h


def test_exact():
    data = h.report()
    assert json.loads(h.OUT.read_bytes()) == data
    arms = data["arms"]
    minus, zero, plus = [s.Rational(x["determinant"]) for x in arms]
    assert zero == s.Rational(1, 17)
    assert minus - plus == s.Rational(7, 243)
    assert data["coefficients"] == ["-1/60", "29/120", "97/60", "17/10", "1"]
    assert data["visits"][0]["score_slopes"] == ["0"] * 6
    assert data["visits"][0] == data["visits"][1]
    rates = np.array([x["equal"] for x in arms])
    assert set(rates[:, data["pair_order"].index("23")]) == {"1/17"}
    a, _, b = map(s.Rational, rates[:, data["pair_order"].index("02")])
    assert b - a == s.Rational(7, 324)


def test_events_and_sector_weights():
    pair = h.m
    order = np.array(pair.WORDS)
    v, g, a, b, ref, x, _, _ = h.experiment()
    v, left = np.array(v, complex), np.array(g.inv() * v.T, complex)
    unit = np.eye(90)

    def proj(i):
        return (unit - np.array(pair.swap(s.eye(90), i, i + 1), float)) / 2

    p = [proj(i) for i in range(5)]
    turns = unit - (1 + 1j) * np.array(p)
    native = [turns[1] @ turns[3], turns[0] @ turns[2] @ turns[4]]
    for gate, small in zip(native, (a, b), strict=True):
        np.testing.assert_allclose(
            gate @ v, v @ np.array(small, complex), rtol=0, atol=1e-14
        )
    det = np.array(pair.initial((0, 1, 2)), float).ravel() / 6
    data = json.loads(h.OUT.read_bytes())
    for row in data["arms"]:
        r = v @ np.array(ref + s.Rational(row["dial"]) * x, complex) @ left
        eigen = np.linalg.eigvalsh(r)
        assert eigen[0] > -1e-13 and (eigen > 0.002).sum() == 5
        start = r
        for parity, gate in zip((1, 0), native, strict=True):

            def mean(matrix):
                return np.einsum("ij,ji", matrix, r)

            assert abs(r.trace() - 1) < 1e-13
            assert abs(det @ r @ det - float(s.Rational(row["determinant"]))) < 1e-13
            for label, rate in zip(data["pair_order"], row["equal"], strict=True):
                i, j = map(int, label)
                assert (
                    abs(
                        r.diagonal()[order[:, i] == order[:, j]].sum()
                        - float(s.Rational(rate))
                    )
                    < 1e-13
                )
            local = [2 * mean(p[0])]
            for j in range(1, 5):
                edge, other = (j, j - 1) if j % 2 == parity else (j - 1, j)
                u = turns[edge]
                local.append(mean(p[edge] + 2 * u.conj().T @ p[other] @ u))
            local.append(2 * mean(p[-1]))
            np.testing.assert_allclose(
                local, np.array([18, 27, 33, 33, 27, 18]) / 17, atol=1e-13, rtol=0
            )
            r = gate @ r @ gate.conj().T
        np.testing.assert_allclose(r, start, atol=1e-13, rtol=0)
