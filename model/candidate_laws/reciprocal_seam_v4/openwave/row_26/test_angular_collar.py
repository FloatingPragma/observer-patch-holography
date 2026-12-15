"""Nested flag checks, including an independent reduction in the colour words."""

import json
from math import log

import numpy as np
import sympy as sp

from . import angular_collar as c


def test_complete_record():
    assert json.loads(c.OUT.read_text()) == json.loads(
        json.dumps(c.report(), default=str)
    )
    assert c.T - c.P == sp.Matrix([[c.R(13, 405), c.R(25, 3456), c.R(2, 9), 0]])
    assert c.P == sp.Matrix([[0, 8, 1]]) * c.TRIPLE * c.STATS / 9
    assert 2**67 > 3**42 and 3**75 < 2**119
    for arms in c.shifts().values():
        for key, (dp, rates) in arms.items():
            for o in rates.values():
                data = c.readings(dp, o)
                a = data["area_slope"]
                if key == "local_ternary":
                    assert o == 0 and a == c.R(31, 4000000)
                    assert data["flag_slope"] == -c.R(339, 400000)
                    assert data["score_log2_log3"] == [
                        -113 * a * 20 / 93,
                        75 * a * 20 / 93,
                    ]
                else:
                    assert o < -c.R(4, 100000) and a == -3 * o / 4000
                    assert data["score_log2_log3"] == [
                        -119 * a * 20 / 9,
                        75 * a * 20 / 9,
                    ]


def test_flag_ledger_and_single_control():
    # Equal ticket at the blank for all nine and all 27 colour microstates.
    p = float(c.FLAG)
    h = -p * log(p) - (1 - p) * log(1 - p)
    assert abs(h + (1 - p) * log(9) + p * log(27) - log(36)) < 1e-14
    assert abs(log((1 - p) / p) + log(3)) < 1e-14
    single = sp.Matrix([[1, 2, 0, 0]]) * c.STATS / 3
    alpha = sp.Matrix([-113, 75]) * c.R(20, 93)
    beta = sp.Matrix([38656, -19968]) / 279

    def gap(x):
        return sp.Matrix(x[2:]) - x[0] * alpha - x[1] * beta

    mismatch = sp.Matrix([134, -84]) / 279
    assert gap(single - c.P) == mismatch
    assert gap(c.T - c.P) == sp.zeros(2, 1)
    assert gap((c.PAIR[1, :] - c.PAIR[0, :]) * c.STATS) == 3 * mismatch / 2


def test_signed_endpoints_independently():
    # Reconstruct raw letter frequencies on the actual GHI and BFA supports.
    n = c.n
    w, words, *_ = n.basis()
    gram_inv = np.linalg.inv(w.T @ w)
    real, imag = n.powers()
    basis = np.asarray(c.u.axes()["drive_for_unit_step"], dtype=float)
    response = []
    for k in (1, 5, 2, 4):
        op = np.asarray(real[k] / n.DEN, float) + 1j * np.asarray(
            imag[k] / n.DEN, float
        )
        op = (op - np.trace(op) * n.EYE / 42) / 42
        response.append(np.sum((w @ op @ gram_inv) * w, axis=1).real)
    frequencies = np.array(response).T @ basis
    for idx, end in enumerate(n.REGIONS):
        for name, (dp, odds) in c.shifts()[end].items():
            slope = (
                frequencies[:, 2 * idx + 1]
                if name == "local_ternary"
                else (2 * frequencies[:, 0] + frequencies[:, 2]) / 3
            )
            for edge, do in odds.items():
                i, j = map(n.LABELS.index, edge)
                assert (
                    abs(-2 * slope[words[:, i] == words[:, j]].sum() - float(do))
                    < 1e-14
                )
            letters = words[:, [n.LABELS.index(x) for x in end]]
            all_same = letters.min(axis=1) == letters.max(axis=1)
            assert abs(slope[all_same].sum() - float(3 * dp[0] / 10)) < 1e-14
