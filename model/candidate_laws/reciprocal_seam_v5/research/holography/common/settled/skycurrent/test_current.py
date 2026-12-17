"""Check the counted contrast, the local comparison and the hidden-label control."""

import json
from fractions import Fraction as F
from math import exp, log
from pathlib import Path

import numpy as np

from . import axial
from . import current as c

DATA = json.loads(Path(__file__).with_name("receipt.json").read_text())


def test_same_registered_launch_and_rotations():
    # Independent check of the Y launches with both signals present.
    where, _, turns = c.double.apparatus()
    basis = np.eye(15, dtype=complex)[:, where]
    for i in (0, 2):
        m = (turns[i] @ basis)[where] * np.exp(1j / 108)
        a = (1 - 1j) * np.eye(2) / 2 + (1 + 1j) * c.sky.PAULI[0] / 2
        c.check(m, np.kron(a, c.sky.EYE) if i == 0 else np.kron(c.sky.EYE, a))
    for word, p in zip(c.ROTATE, c.SIGMA, strict=True):
        gate = np.array(
            [[complex(a, b) for a, b in row] for row in c.filters.exact(word)]
        )
        z = np.vdot(p, gate)
        c.check(abs(z), 1)
        c.check(gate, z * p / 2)
    # Invariance under the two physically generated common quarter turns
    # restricts the 16-dimensional real effect space to two dimensions.
    actions = []
    for unitary in (a, np.diag([1, 1j])):
        u = np.kron(unitary, unitary)
        actions.append(
            [
                (u.conj().T @ np.kron(t, s) @ u - np.kron(t, s)).ravel()
                for t in c.SIGMA
                for s in c.SIGMA
            ]
        )
    z = np.hstack(actions)
    assert np.linalg.matrix_rank(np.c_[z.real, z.imag], tol=1e-9) == 14


def test_rest_price_and_loss_of_label():
    rest = next(c.filters.survey(True))
    # The same marginal can be paired independently or by shared pole label.
    for pair, price in (
        (np.eye(4) / 4, 0),
        (np.diag([0.5, 0, 0, 0.5]), -1),
        (np.diag([1, 0, 0, 0]), -1),
    ):
        *_, before, after = c.test_bank(rest, pair)
        c.check([before, after], c.Q * price)
    for z in (0.0, 0.75, 1.0):
        check = c.paired.compare("", c.Q, [0, 0, z])
        c.check(check[0], -c.Q * z * z)


def test_three_axis_score_operator_and_arbitrary_input():
    for filter_ in c.filters.survey(True):
        d2 = float(filter_.gain) ** 2
        h = filter_.target @ filter_.target
        for timing in ("before", "after"):
            four = [
                c.instrument(filter_, timing, j)[0][-3:-1].sum(axis=0) for j in range(4)
            ]
            charge = 4 * sum(w * m for w, m in zip(c.WEIGHTS, four, strict=True)) / d2
            t = np.eye(4) if timing == "before" else np.kron(h, h) / d2
            c.check(charge, 4 * c.paired.SINGLET - t)
    # The Pauli algebra proof above applies to correlated inputs as well.


def test_receipt_and_finite_sampling():
    replay = c.run()
    assert replay["source"]["manifest"] == DATA["source"]["manifest"]
    assert replay["source"]["extract"] == DATA["source"]["extract"]
    assert 1 - 1e-12 < sum(DATA["spare"]["misses"]) + DATA["spare"]["ready"] < 1 + 1e-12
    for record in (DATA, replay):
        scale = record["spare"]["ready"]
        n = record["N"]
        L = log(2 * 80 * 1e7)
        for name, b in record["survey"].items():
            assert F(b["carried"]) == -F(9, 32)
            for timing, reference in (("before", "carried"), ("after", "local")):
                rows = np.array(b[timing]["counts"])
                assert np.all(rows.sum(axis=1) == n)
                p = scale * np.array(list(map(float, map(F, b[timing + "_middle"]))))
                eps = np.sqrt(2 * p * (1 - p) * L / n) + 2 * L / (3 * n)
                assert np.all(abs(c.middle(rows) / n - p) < eps)
                bound = 4 * (abs(c.WEIGHTS) @ eps) / (scale * float(F(b["d"])) ** 2)
                assert (
                    abs(b[timing]["observed"] - float(F(b[reference]))) < bound < 0.08
                )
            if name != "0":
                assert abs(b["before"]["observed"] - b["after"]["observed"]) > 0.2


def test_axial_identification_and_held_setting():
    # Independent Pauli decomposition on the entire rail-symmetric subspace.
    matrix, inverse, weights = axial.design()
    assert np.array_equal(matrix @ inverse, np.eye(10))
    swap = np.eye(4)[[0, 2, 1, 3]]
    for row, op in zip(
        [*matrix, axial.charge(list(c.filters.survey(True))[-1])],
        axial.detectors(),
        strict=True,
    ):
        lifted = sum(
            float(t) * np.kron(c.SIGMA[i], c.SIGMA[j])
            for t, (i, j) in zip(row, c.paired.COORDS, strict=True)
        )
        c.check(lifted + swap @ lifted @ swap, op + swap @ op @ swap)
    # Coarse plain records coincide. A resolved post-rotation miss separates.
    positive_y = list(c.filters.survey(True))[3]
    stages, details = c.instrument(positive_y, "after", 0)
    delta = c.law(1) - c.law(-1)
    c.check(c.prob(stages, delta), 0)
    c.check(np.max(abs(c.prob(details, delta))), 3 / 4096)
    h = DATA["alternatives"]["held"]
    for key, price in (("plus", 289), ("minus", 287)):
        a = h[key]
        draws = np.array(a["counts"])
        assert np.all(draws.sum(axis=1) == axial.N)
        assert F(a["corrected_probabilities"][-1]) == F(price, 65536)
        c.check(weights.astype(float) @ draws[:10, -1] / axial.N, a["prediction"])
        p = DATA["spare"]["ready"] * price / 65536
        assert abs(a["prediction"] - p) < 2.5e-6 and abs(a["observed"] - p) < 1e-5
    assert h["plus"]["observed"] - h["minus"]["observed"] > 2e-5
    # Simultaneous sampling bounds for two predictions and two holdouts.
    error = 4 * exp(-2 * axial.N * (2.5e-6) ** 2 / sum(weights**2))
    error += 4 * exp(-axial.N * 1e-10 / (2 * (0.0066 + 1e-5 / 3)))
    assert error < 1e-11


def test_volume_slope_from_finite_changes():
    from math import asin, sin

    from scipy.optimize import brentq

    q, z = 0.5, 0.75
    vol = c.balls.volume(q, asin(z))
    data = c.shell()
    for i, f in enumerate(c.filters.survey(True)):
        n = np.array(list(map(float, f.normal)))

        def measured(p, n=n):
            r = sin(brentq(lambda t: c.balls.volume(1 - p, t) - vol, 0, 1.55))
            return (1 - p) * (1 - r * r - (n[0] + r * n[3]) ** 2)

        eps = 1e-5
        assert (
            abs(
                (measured(0.5 + eps) - measured(0.5 - eps)) / (2 * eps)
                - data["local"][i]
            )
            < 1e-7
        )
    assert data["local"][6] < 0 < data["carried"] < data["local"][5]
