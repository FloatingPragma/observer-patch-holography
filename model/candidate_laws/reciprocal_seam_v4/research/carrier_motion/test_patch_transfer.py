"""Check the inferred return against the isolated contact formula, after prediction."""

import json
from math import pi

import numpy as np
import pytest

from . import patch_report
from . import patch_transfer as pt
from .test_motion import same, saved


def analytic():
    # Distances on the enrolled tree through X to the fixed exterior H.
    electric = np.array([2, 3, 1, 3, 2, 0, 4, 4, 3]) / 108
    word = [["PK"], ["PV"], ["PW", "VX"], ["WZ", "XT", "VH"], ["WY"]]
    u = [np.eye(9)]
    for row in word:
        gate = np.diag(np.exp(-1j * electric))
        for e in row:
            i, j = map(pt.M.index, e)
            a, b = electric[[i, j]]
            d = (a - b) / 2
            w = np.hypot(d, pi / 4)
            h = np.array([[d, -pi / 4], [-pi / 4, -d]])
            gate[np.ix_([i, j], [i, j])] = np.exp(-1j * (pi / 4 + (a + b) / 2)) * (
                np.cos(w) * np.eye(2) - 1j * np.sin(w) * h / w
            )
        u.append(gate @ u[-1])
    return u


def first(f, team):
    ii = [pt.M.index(k) for k in team]
    q = np.eye(9)
    q[ii, ii] = 0
    a = q @ f
    c = np.vstack([f[ii] @ np.linalg.matrix_power(a, k) for k in range(3)])
    return a, c


def test_replay_and_calibration():
    data = saved("patch_arrivals")
    f = analytic()[-1]
    prediction = pt.make()
    same(prediction, saved("patch_transfer"))
    same(patch_report.make(), saved("patch_report"))
    assert prediction["loss_failure"] < 5.2e-11
    assert prediction["overlap"] < 1e-8
    inferred = np.array(prediction["return_real"]) + 1j * np.array(
        prediction["return_imag"]
    )
    assert np.linalg.norm(f - inferred) < 5e-8
    for team in data["teams"]:
        a, c = first(f, team)
        h = c.conj().T @ c
        assert (
            np.linalg.norm(
                h
                + np.linalg.matrix_power(a, 3).conj().T @ np.linalg.matrix_power(a, 3)
                - np.eye(9)
            )
            < 1e-13
        )
        empirical = np.array(prediction["teams"][team]["total_spectrum"])
        assert abs(np.linalg.eigvalsh(h) - empirical).max() < 2e-9
        assert (
            np.linalg.norm(np.linalg.matrix_power(a, 18)) ** 2
            < prediction["teams"][team]["loss_bound"]
            < 1
        )
        if team == "PKV":
            assert np.linalg.matrix_rank(c) == 7
            assert not c[[4, 7]].any()
        else:
            assert np.linalg.matrix_rank(c) == 9
            # An arbitrary coherent input and a two-slot comparison
            # reconstruct the same expectations under the isometry.
            stack = np.vstack(
                [
                    f[[pt.M.index(j) for j in team]] @ np.linalg.matrix_power(a, n)
                    for n in range(400)
                ]
            )
            assert np.linalg.norm(stack.conj().T @ stack - np.eye(9)) < 1e-11
            x0 = np.exp(1j * np.arange(9)) / 3
            op = np.outer(x0, x0.conj())
            y = stack @ x0
            assert abs(y.conj() @ stack @ op @ stack.conj().T @ y - 1) < 1e-11


def test_phase_control():
    f = analytic()[-1]
    g = f.copy()
    g[[pt.M.index(i) for i in "KHZ"]] *= -1
    assert np.linalg.norm(f - g) > 3
    assert np.linalg.norm(first(f, "KHZ")[1] + first(g, "KHZ")[1]) < 1e-13
    assert np.linalg.norm(first(f, "VWT")[1] - first(g, "VWT")[1]) > 1
    record = saved("patch_report")["nine"]
    for team in pt.ENDS:
        assert record[team]["same_arrivals"] < 1e-10
        assert record[team]["phase_gap"] > 0.99999
        assert record[team]["counts"] == 378
        assert record[team]["max_error"] < 1.3e-8
    assert record["alternate"]["max_error"] > 0.65


def test_without_coherent_reference():
    raw = json.loads(pt.FILE.read_bytes())["teams"]["KHZ"]
    # The first probabilities and total Gram survive erasing phases.
    # A mixed reference without any cross terms fails the calibration.
    gaps = raw["reference"][:9]
    raw["reference"][9:] = [
        (gaps[i] + gaps[j]) // 2
        for i in range(9)
        for j in range(i + 1, 9)
        for _ in (0, 1)
    ]
    with pytest.raises(AssertionError):
        pt.decode("KHZ", raw)
