"""Independent effect identities for the second probe, with explicit colour rays."""

import json
from fractions import Fraction as F

import numpy as np

from . import beam_probe as b


def rays():
    basis = list(np.eye(3))
    j = np.arange(3)
    w = np.exp(2j * np.pi / 3)
    for m in range(3):
        basis.extend(w ** (m * j * j + n * j) / np.sqrt(3) for n in range(3))
    P = np.stack([np.outer(x, x.conj()) for x in basis])
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    assert np.max(abs(sum(np.kron(x, x) for x in P) - np.eye(9) - swap)) < 1e-13
    return P


def test_all_matrix_elements():
    # Pull each matched effect back to HGI (array axes G,H,I).
    # An unused D is traced locally. No permutation-sum contraction.
    eye = np.eye(27)
    X, Y, Z = [
        eye.reshape(3, 3, 3, 27).swapaxes(i, j).reshape(27, 27)
        for i, j in [(0, 1), (0, 2), (1, 2)]
    ]
    V = (eye + 1j * Y) / (1 + 1j)
    step = V @ (eye + 1j * X) / (1 + 1j)
    observables = np.stack(
        [eye, *[(eye - S) / 2 - eye / 3 for S in (X, Y, Z)], -1j * (X @ Y - Y @ X) / 4]
    )
    P = rays()
    M = P - np.eye(3) / 3
    g = np.kron(M, np.eye(9))
    B = (g + eye / 3) / 2
    rows = b.source_rows(json.loads(b.RAW.read_bytes()))
    for n, row in enumerate(rows):
        W = step.conj().T @ B @ step

        def discard(r, W=W):
            return np.kron(
                np.eye(3), np.einsum("naibj,nba->nij", W.reshape(12, 3, 9, 3, 9), r)
            )

        R = (discard(M) + 1j * (W @ g - g @ W)) / 2
        full = V.conj().T @ R @ V
        predicted = np.einsum("i,ijk->jk", np.array(row, float), observables)
        assert np.max(abs(predicted - full.mean(0))) < 1e-13
        if n == 0:
            # Fixing a tag instead of averaging leaves a detectable error.
            assert np.max(abs(predicted - full[0])) > 0.01
        B = (W + discard(np.broadcast_to(np.eye(3) / 3, M.shape))) / 2


def test_exact_moments_and_gain_control():
    data = b.make()
    assert json.loads(json.dumps(data, default=str)) == json.loads(
        (b.HERE / "beam_probe.json").read_bytes()
    )
    a = data["arms"]
    for arm in ("+", "-"):
        hidden = a["hidden" + arm]
        ordinary = a["ordinary" + arm]
        assert hidden["H7"] == ordinary["H7"]
        assert hidden["chi"] != ordinary["chi"]
        assert a["hidden" + arm + " reset I"] == a["blank"]
        for g in (F(1, 3), F(4, 5)):
            prompt = g / 3
            score = (9 * g * hidden["D11"] + 8 * g * hidden["D16"]) / (3 * prompt)
            assert F(5, 6) - score == hidden["chi"]
    assert a["hidden+"]["delay_from_D5"] - a["hidden-"]["delay_from_D5"] == F(5, 3)
    assert a["ordinary+"]["delay_from_D5"] - a["ordinary-"]["delay_from_D5"] == F(
        5, 192
    )


def test_long_sum():
    # Independent numerical summation far beyond the measured prefix.
    for i, x in enumerate(b.make()["numerators_ascending"]):
        h = []
        for j in range(360):
            rhs = float(x[j]) if j < 8 else 0
            rhs -= sum(y * c for y, c in zip(reversed(h), b.DEN[1:]))
            h.append(rhs / b.DEN[0])
        assert abs(sum(h) - (1 / 3 if i == 0 else 0)) < 1e-13
        moment = 3 * sum((1 + 5 * n) * y for n, y in enumerate(h, 1))
        assert abs(moment - [31, 5 / 32, -25 / 16, 95 / 32, 20][i]) < 1e-11
