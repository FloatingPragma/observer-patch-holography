"""Independent full five-level calculation and checks against prior commitments."""

import json

from flint import arb, ctx
import numpy as np
import pytest
from scipy.linalg import expm

from ...chime import ports
from ...unison_spindle import law as spindle
from ...unison_weave import law as weave
from . import proof, receipt

BOUNDS = json.loads((receipt.HERE / "bound.json").read_bytes())


def test_suffix_and_boxes():
    assert proof.report() == BOUNDS
    assert BOUNDS["negative_first_partial_1e4"] == [226, 321]
    assert BOUNDS["negative_diagonal_derivative_1e4"] == [344, 491]
    with ctx.workprec(proof.BITS):
        boxes = list(proof.grid())
        assert len(boxes) == 528
        for a, b, d in boxes:
            assert a.rad() >= arb(1) / 64 and b.rad() >= arb(1) / 64
            assert d == (a.mid() == b.mid())
        expected = {
            (arb(i) / 64, arb(j) / 64)
            for j in range(1, 64, 2)
            for i in range(1, j + 1, 2)
        }
        assert {(a.mid(), b.mid()) for a, b, _ in boxes} == expected


def test_corrupted_readings():
    for key in ("lo", "lab", "words", "sign"):
        packet = json.loads(receipt.FILE.read_bytes())
        if key == "sign":
            packet[key] *= -1
        else:
            packet["writes"][1][key][0] += 1
        with pytest.raises(ValueError):
            receipt.read(packet)


def test_five_level_prediction_and_gradients():
    openings, prior = receipt.read()
    assert json.loads(receipt.FILE.read_bytes())["sign"] == -1
    gates = [
        ports.pulse(j, (lo - hi) / np.sqrt(12))
        for (lo, hi), j in zip(openings, [0, 1, 5], strict=True)
    ]
    A, M, B = gates
    D = -1j * np.pi / 6 * spindle.G
    np.testing.assert_allclose(M @ D, D @ M, rtol=0, atol=1e-14)
    assert min(np.linalg.norm(D @ u - u @ D) for u in [A, B]) > 0.01
    begin = weave.PLUS
    end = weave.TEST[0].conj() @ np.linalg.matrix_power(spindle.STEP, 46)

    def direct(a, m, b, extra=0):
        # Retain the middle gate at its own instant and differentiate
        # without the sparse polynomial or its commuting-gate reduction.
        x = expm((1 - b + extra) * D)
        y = expm((b - m) * D)
        z = expm((m - a) * D)
        w = expm(a * D)
        amp = end @ x @ B @ y @ M @ z @ A @ w @ begin
        da = end @ x @ B @ y @ M @ z @ (A @ D - D @ A) @ w @ begin
        db = end @ x @ (B @ D - D @ B) @ y @ M @ z @ A @ w @ begin
        return np.array(
            [
                abs(amp) ** 2,
                2 * (amp.conjugate() * da).real,
                2 * (amp.conjugate() * db).real,
            ]
        )

    assert direct(1, 1, 1)[0] == pytest.approx(prior, abs=1e-12, rel=0)
    at65, at66 = [direct(1 / 3, 2 / 3, 1, extra)[0] - prior for extra in (0.065, 0.066)]
    assert 0.0001 < at65 < 0.0002 and -0.0002 < at66 < -0.0001
    with ctx.workprec(proof.BITS):
        poly = proof.polynomial(openings)
        for j in range(11):
            for i in range(j + 1):
                a, b = i / 10, j / 10
                result = [float(v) for v in proof.value(poly, arb(i) / 10, arb(j) / 10)]
                for mid in [a, (a + b) / 2, b]:
                    np.testing.assert_allclose(
                        direct(a, mid, b), result, atol=1e-12, rtol=0
                    )
                delta = result[0] - prior
                assert (
                    0.0226 * (b - a) + 0.0344 * (1 - b) - 1e-12
                    <= delta
                    <= 0.0321 * (b - a) + 0.0491 * (1 - b) + 1e-12
                )
