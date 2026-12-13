"""Charge-stationary ambiguities, an independent pulse reader and error budget."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...runner import check
from . import twins as t

REC = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(t.read(), REC)
    first, second, control = REC["runs"]
    for x in REC["runs"]:
        assert x["max_word_error"] < 1e-13
        assert min(x["weights"]) > 0.001
        np.testing.assert_allclose(x["prediction"], x["observed"], atol=6e-8, rtol=0)
    assert first["observed"][0] > 0.003 and abs(first["observed"][1]) < 0.00003
    assert second["observed"][1] > 0.03 and abs(second["observed"][0]) < 0.00024
    assert max(map(abs, control["observed"])) < 1e-12


def test_stationary_dimension_over_rationals():
    # Project all population differences due to allowed swaps onto reversal-even
    # probabilities. Every layer must conserve the mass in each connected block.
    pairs = list(combinations(range(6), 2))
    identity = sp.eye(15)
    even = sp.Matrix.vstack(
        *[
            identity[i, :] + identity[pairs.index((5 - b, 5 - a)), :]
            for i, (a, b) in enumerate(pairs)
        ]
    )
    pieces = []
    for cuts in ([2], [1, 3], [0, 4]):
        moves = []
        for k in cuts:
            for i, pair in enumerate(pairs):
                if k in pair and k + 1 not in pair:
                    j = pairs.index(tuple(x + (x == k) for x in pair))
                    moves.append(even[i, :] - even[j, :])
        pieces.append(sp.Matrix.vstack(*moves))
    assert even.rank() == 9
    assert [x.rank() for x in pieces] == [2, 4, 4]
    assert sp.Matrix.vstack(*pieces).rank() == 8
    assert (
        even.rank() + sum(x.rank() for x in pieces) - sp.Matrix.vstack(*pieces).rank()
        == 11
    )


def test_phase_reader_rebuilt_in_position_order():
    # Rank potentials reproduce the unpulsed spectrum without Sector. The
    # pulse becomes a phase on a lower at 14, never a detuning of 53.
    u, _ = t.d.prediction(t.ZERO, np.pi / 4, 1 / 108)
    eigen, v = np.linalg.eig(u)
    order = (-np.angle(eigen) % (2 * np.pi)).argsort()
    v = v[:, order]
    left, right = np.array(t.d.PAIRS).T
    p, r = (left == 0).astype(float), (right == 5).astype(float)
    for entry in REC["lines"]:
        i, j = entry["pair"]
        assert abs(abs(np.vdot(v[:, i], p * v[:, j])) ** 2 - entry["square"]) < 1e-12
    for q, stop in [(7, list(range(3, 17))), (21, t.STOP)]:
        for sign, ports in enumerate((-q, q)):
            phase = np.exp(1j * 8 * ports / 108 * p)
            out = []
            for n in stop:
                receiver = np.linalg.matrix_power(u, n)[r == 1]
                readings = abs(receiver @ (phase[:, None] * v)) ** 2
                out.append(readings.sum(axis=0))
                # Keeping the complete position record at launch leaves the
                # pulse as a scalar on each term, never a connected response.
                np.testing.assert_allclose(
                    abs(receiver * phase) ** 2, abs(receiver) ** 2, atol=1e-14, rtol=0
                )
            if q == 7:
                np.testing.assert_allclose(
                    out, REC["training_ports"][sign], atol=1e-12, rtol=0
                )
            else:
                for row in REC["runs"]:
                    np.testing.assert_allclose(
                        np.array(out) @ row["weights"],
                        row["ports"][sign],
                        atol=1e-11,
                        rtol=0,
                    )


def test_line_formula_and_noise():
    steps, v, left, right, _ = t.spectrum(REC["chart"])
    u = steps[-1]
    pulse = t.bank(REC["chart"], steps, v, right, 21, 48)
    norm = 4 * np.sin(168 / 108)
    for n in [1, 2, 3, 17, 47]:
        evolved = np.linalg.matrix_power(u, n)
        product = (evolved @ v).conj() * (
            right[:, None] * (evolved @ (left[:, None] * v))
        )
        np.testing.assert_allclose(
            pulse[0, n] - pulse[1, n], norm * product.sum(0).imag, atol=1e-12, rtol=0
        )
    assert abs(pulse[0, :3] - pulse[1, :3]).max() < 1e-13
    train = np.array(REC["training_ports"])
    A = np.vstack([np.ones(15), train[0] - train[1]])
    eps = 1e-8
    assert np.linalg.svd(A, compute_uv=False)[-1] - 2 * np.sqrt(210) * eps > 0.0045
    assert 4 * np.sqrt(28) * eps / 0.0045 < 0.000048
    assert 2 * np.arcsin(np.sqrt(2) * eps / (0.116 - np.sqrt(2) * eps)) < 2.5e-7
    for row in REC["runs"]:
        assert (
            sum(
                abs(row["weights"][a] - row["weights"][b]) * x["square"]
                for (a, b), x in zip(t.LINES, REC["lines"], strict=True)
            )
            < 0.009
        )
    error = 4 * 2 * (0.072 * 0.000048 + 1e-8) + 4 * 0.01 * (2 * t.COUNT / 3) * 2.5e-7
    error += 1 / (t.COUNT * np.sin(0.099 / 2)) ** 2
    lo, hi = REC["calibration"]["chi_interval"]
    assert 8 * t.HELD * (hi - lo) < 8e-7
    assert error + 4 * eps + 4 * 0.01 * 8e-7 < 0.00009
