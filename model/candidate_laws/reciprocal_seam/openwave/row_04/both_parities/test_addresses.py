"""Independent address coverage and finite-precision checks."""

from itertools import product
from math import sqrt, expm1
import json
import numpy as np
from scipy.linalg import expm
from . import addresses as a

R = json.loads(a.FILE.read_bytes())


def test_chain():
    assert a.run() == R
    assert len(R["products"]) == 28
    for i in (0, 1):
        for x, y in product((0, 1), repeat=2):
            v = R["rows"][4 * i + x + 2 * y]
            assert v["location"] == f"{x}{y}" and v["move"] == f"{x}{i ^ y}"
            assert v["writes"] == [3 * x, 3 * (y - i)]


def test_visibility():
    # In a single harmonic line the two X tests act on a finite matrix
    # model. A wrong label remains invisible even with a number reference.
    n = 12
    b = np.diag(np.sqrt(np.arange(1, n)), 1)

    def trials(i, mode, j):
        packet = np.eye(n)[:, j]
        states = []
        for y, x in product((0, 1), repeat=2):
            displacement = expm((0.14 * x + 0.19 * (y - i)) * (b.T - b))
            u = displacement @ packet
            if not x and (not y if mode == "fixed" else y == i):
                u[1:] *= -1
            states.append(displacement.T @ u)
        return (
            sum(np.linalg.norm(states[k] - states[k ^ (1 << i)]) ** 2 for k in range(4))
            / 16
        )

    for i in range(2):
        assert abs(trials(i, "label", 0) - R["label_control"][i] / a.U) < 1e-12
        assert abs(trials(i, "label", 1) - R["held_control"][i] / a.U) < 1e-12
    assert trials(0, "fixed", 0) < 1e-12
    assert abs(trials(1, "fixed", 0) + expm1(-(0.19**2)) / 2) < 1e-12


def test_two_comparisons():
    # Keep four occupations, including a silent high one. A constraint
    # matrix for the reduced branches has kernel only at a common vector.
    b = np.diag(np.sqrt(np.arange(1, 4)), 1)
    rows = []
    for i in (0, 1):
        small = []
        for y, x in product((0, 1), repeat=2):
            D = expm((0.14 * x + 0.19 * (y - i)) * (b.T - b))
            small.append(D.T @ np.diag(D[:, 0]))
        for k in (0, 2 if i == 0 else 1):
            z = np.zeros((4, 16))
            for idx, sign in [(k, 1), (k ^ (1 << i), -1)]:
                z[:, idx * 4 : idx * 4 + 4] = sign * small[idx]
            rows.extend(z)
    M = np.asarray(rows)
    assert np.linalg.norm(M @ np.ones(16)) < 1e-12
    assert np.linalg.matrix_rank(M, tol=1e-11) == 15
    for group in (M[:8], M[8:]):
        assert np.linalg.matrix_rank(group) < 15


def test_budget():
    d = json.loads(a.m.FILE.read_bytes())
    for i, j, w in R["edges"]:
        x, y = R["rows"][i], R["rows"][j]
        f = sqrt(8)
        for z in (x, y):
            if z["move"] != "00":
                t = next(
                    q["power"]
                    for q in d["records"]
                    if q["sign"] == z["sign"] and q["move"] == z["move"]
                )
                f += sqrt(expm1((sum(t) + 13) / a.U))
        assert 0 <= w / 1e6 - f < 1e-6
    assert R["factors"] == [1027239, 1358532, 1030258, 367611]
    assert 0.98331 < R["retention"] / a.U < 0.98332
    assert (1 - R["mean_failure"] / a.U) ** R["shots"] < 0.01 / 164
