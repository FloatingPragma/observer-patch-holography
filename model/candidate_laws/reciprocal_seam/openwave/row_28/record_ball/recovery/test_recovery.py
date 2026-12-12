"""Check raw events, continuation synthesis and the putative horizon."""

import json
from math import asinh, log, pi, sqrt

import numpy as np
import pytest

from . import read as r

UNIT = r.UNIT


@pytest.mark.xfail(strict=False, reason="eigh axes in a degenerate eigenspace depend on the LAPACK build; the receipt is reproduced on the authors' machines")
def test_receipt_and_terminal_message():
    data = r.record()
    assert data == json.loads((r.HERE / "record.json").read_bytes())
    for arm, w in zip(data["tests"], [3 / 8, 1 / 8], strict=True):
        (loss,) = arm["first"]["losses"]
        assert loss["u"] == w and loss["maximum"] == 0
        assert arm["same_weight"]["end"]["maximum"] == w
        assert arm["terminal_half"]["end"]["maximum"] == 0
        assert arm["first"]["end"]["maximum"] == 1 - 2 * w
        assert arm["terminal_half"]["both_lost_and_odd"] == 0
        for name, weights in [
            ("omitted", [1 - w, w]),
            ("inserted", [1 - w, 0]),
            ("reassigned", [0, w]),
            ("stopped", [1 - w, 0]),
        ]:
            row = arm[name]
            assert row["sent_by_outcome"] == weights
            z = np.array(row["joint_Z"])
            np.testing.assert_allclose(z.sum(axis=1), [[0.5 - w, 0.5], [w, 0]])
            assert row["home"][0] == [0] * 3
            p = 0 if name == "stopped" else sum(weights)
            np.testing.assert_allclose(
                row["home"][1:],
                p * np.array([[4 / 9, -4 / 9, 0], [26 / 27, -406 / 405, -16 / 405]]),
                atol=1e-10,
                rtol=0,
            )


def test_equal_filters_keep_the_declared_colour_frame():
    for angle, w in [(2 * pi / 3, 3 / 8), (pi / 3, 1 / 8)]:
        kept, _ = r.visit(r.START, angle)
        for g, weight, z in [
            (r.START, w, [(1 - w) / 2, -(1 - w) / 2]),
            (kept, 1 / 2, [(1 - 2 * w) / 4, -1 / 4]),
        ]:
            direct = r.fixed_fraction(g, weight, UNIT)
            swapped = r.fixed_fraction(g, weight, r.ball.X)
            assert [loss["v"] for loss in direct["losses"]] == [[0, 0, t] for t in z]
            assert swapped["losses"] == direct["losses"][::-1]
            for key in ("end", "both_lost_and_odd", "squared_local"):
                assert direct[key] == swapped[key]


def test_exchange_and_balance_without_analyser():
    psi = np.kron(r.START.reshape(4), [1, 0])
    for angle in (pi / 3, 2 * pi / 3):
        out = (np.kron(UNIT, r.ball.exchange(angle)) @ psi).reshape(2, 2, 2)
        for j, part in enumerate(r.visit(r.START, angle)):
            np.testing.assert_allclose(
                r.ball.marginal(part), r.ball.marginal(out[:, :, j]), atol=1e-14
            )
    a, b = map(r.balance, [False, True])
    assert (a["visits"], b["visits"]) == (2, 4)
    for key in ["middle", "end", "both_lost_and_odd", "squared_local"]:
        assert a[key] == b[key]
    assert a["end"]["u"] == a["middle"]["maximum"] == 0.25
    assert a["middle"]["hand"] == 0.8
    assert a["both_lost_and_odd"] == 9 / 64
    assert abs(a["end"]["receive"] - log(4)) < 1e-10
    for logbook in (a, b):
        assert sum(x["u"] for x in logbook["losses"]) == 0.75


def test_cone_and_midpoint():
    rng = np.random.default_rng(202)

    def random_matrix():
        return rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))

    for i in range(32):
        g = random_matrix()
        g /= 2 * np.linalg.norm(g)
        a = r.ball.marginal(g)
        axes = np.linalg.qr(random_matrix())[0]
        weights = [0.3, 1 if i % 2 else 0.6]
        b = g @ axes @ np.diag(weights) @ axes.conj().T @ g.conj().T
        end, losses, _ = r.synthesize(g, b)
        r.interval(g, end, losses)
        u, w = [x.trace().real for x in (a, b)]
        v, z = map(r.signs, (a, b))
        p = 0 if i % 2 else np.linalg.det(a - b).real
        m = 2 * sqrt(u * w + p) * sqrt(u * w) / (u + w)
        y = (w * v + u * z) / (u + w)
        mid = (m * UNIT + sum(k * t for k, t in zip(y, r.ball.PAULI, strict=True))) / 2
        through, _, _ = r.synthesize(g, mid)
        r.synthesize(through, b)
        for loss, product in [(a - mid, u * m), (mid - b, m * w)]:
            np.testing.assert_allclose(
                np.linalg.det(loss) / product,
                (sqrt(1 + p / (u * w)) - 1) / 2,
                atol=1e-14,
            )
        with pytest.raises(ValueError):
            r.synthesize(g, a + 0.01 * r.ball.Y)
    _, pure = r.visit(r.START, pi / 3)
    with pytest.raises(ValueError):
        r.synthesize(pure, UNIT / 1000)


def test_expanding_and_stationary():
    data = r.expansion()
    first = data["initial"]
    assert first["signed"] == 1 / 64
    for name, area in [("equal_loss", 1 / 9), ("equal_fraction", 1 / 36)]:
        arm = data[name]
        assert arm["final"]["both"] == 9 / 64
        assert abs(arm["final"]["angular_area"] - area) < 1e-10
        for out in arm["histories"]:
            u = out["end"]["u"]
            assert u == 3 / 8
            assert abs(1 - out["end"]["hand"] ** 2 - area) < 2e-10
            odds = out["both_lost_and_odd"]
            length = 2 * asinh(sqrt(odds / (u * 3 / 4)))
            if name == "equal_loss":
                assert odds == 9 / 256
                assert abs(length - log(2)) < 1e-13
            else:
                assert sqrt(35 / 36) * log(2) < length < log(2)


def test_modular_and_clock_scale():
    # Adjoints of the normalized and unnormalized modular powers agree.
    g, _ = r.visit(r.START, 2 * pi / 3)
    a = r.ball.marginal(g)

    def evolved(m):
        w, axes = np.linalg.eigh(m)
        unitary = axes @ np.diag(w ** (1j * 0.7)) @ axes.conj().T
        return unitary @ r.ball.X @ unitary.conj().T

    for f in (1, 0.5, 0.125):
        np.testing.assert_allclose(evolved(a * f), evolved(a), atol=1e-14)
        np.testing.assert_allclose(evolved(UNIT * f), r.ball.X, atol=1e-14)
    radius = sqrt(20 * 4**202 * 1.6309682414 / (4 * pi))
    assert 7.1782e60 < log(2) * radius < 7.1783e60
    assert 9.6562e-62 < 1 / radius < 9.6563e-62
