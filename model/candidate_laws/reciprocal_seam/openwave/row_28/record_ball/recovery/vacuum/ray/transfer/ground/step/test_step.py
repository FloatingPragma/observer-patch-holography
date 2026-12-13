import json
from math import pi, cos, sqrt
import numpy as np

from . import read


def test_replay():
    assert read.audit() == json.loads((read.HERE / "record.json").read_bytes())


def test_fixed_exposures():
    for theta in [0, pi / 3, pi / 2, 3 * pi / 2, -1.7]:
        mark = read.mark(theta)
        s = cos(theta / 2) ** 2
        assert abs(mark["x"] - (1 - s) / (1 + s)) < 1e-14
        assert abs(mark["squared_hand"] - 4 * s / (1 + s) ** 2) < 1e-12
        assert abs(mark["return_odd"] - (1 - s) ** 2 / 4) < 1e-14
        assert mark["odd"] == 0


def test_controls():
    prior = json.loads((read.scale.HERE / "record.json").read_bytes())
    for station in prior["stations"]:
        blank, side, live = station["rates"]
        assert read.command([blank, side, blank]) == dict(
            status="resolved", direct=0.0, amplified=0.0
        )
        assert read.command([blank, blank, live]) == dict(
            status="park", direct=0.0, amplified=0.0
        )
        # The same detection record drives different marks at the two gains.
        out = read.command(station["rates"])
        assert 0 < read.mark(out["direct"])["x"] < 1e-6
        assert abs(read.mark(out["amplified"])["x"] - 1 / 3) < 1e-8


def test_ensemble_average_from_exchange_matrices():
    # Quadrature over the classical record before every new pair.
    roots, weights = np.polynomial.hermite.hermgauss(32)
    for var, mu in [
        (4.11035495127257, -1 / 27),
        (4.16289356892077, 1 / 243),
        (4.16, 0),
    ]:
        n = read.COPIES
        pair = np.zeros((4, 4), complex)
        lost = np.zeros((2, 2), complex)
        for x, w in zip(roots, weights, strict=True):
            angle = read.GAIN * (mu + 2 * sqrt(var / n) * x)
            state, loss = read.rec.visit(read.rec.START, angle, read.frame())
            pair += np.outer(state.flatten(), state.conj().flatten()) * w / sqrt(pi)
            lost += read.ball.marginal(loss) * w / sqrt(pi)
        result = read.pooled(mu, var, n)
        assert abs(pair.trace() - result["retained"]) < 1e-13
        assert abs(read.mixed(pair) ** 2 - result["first_hand_squared"]) < 1e-13
        assert abs(np.linalg.det(lost)) < 1e-14
        assert abs(np.trace(pair @ pair) / pair.trace() ** 2 - result["purity"]) < 1e-13
        assert result["shortfall"] > 0


def test_direct_c5_order_and_first_hand():
    # Propagate both colour branches separately at every field quadrature.
    parent = json.loads((read.ground.HERE / "record.json").read_bytes())
    nodes, weights = np.polynomial.hermite.hermgauss(24)
    for station in parent["passive"]:
        prediction = read.coupled(station)
        e = station["edge"]
        for case, mu, rotor in [
            ("tuned", -1 / 27 if e == 51 else 1 / 243, -1j if e == 51 else 1j),
            ("tuned_blank", 0, -1j if e == 51 else 1j),
            ("plain_blank", 0, 1),
        ]:
            eta = 0.5 if case == "plain_blank" else prediction["calibrated_split"]
            angle = np.arcsin(np.sqrt(eta))
            u = read.ball.exchange(angle)[1:3, 1:3]
            t = u.conj().T @ np.diag([1.0, -1.0]) @ u
            g = read.rec.START @ read.frame()
            pair = np.zeros((4, 4), complex)
            lost = np.zeros((2, 2), complex)
            for node, weight in zip(nodes, weights, strict=True):
                f = mu + node * sqrt(2 * station["variance"])
                rates = np.exp(-1j * (f + np.array([2.0, -2.0])) ** 2 / 108)
                stay, exchange = t @ np.diag(rates * [1.0, rotor]) @ t[:, 0]
                surviving = (g @ np.diag([rates[0], stay])).ravel()
                pair += np.outer(surviving, surviving.conj()) * weight / sqrt(pi)
                lost += (
                    read.ball.marginal(g @ np.diag([0.0, exchange])) * weight / sqrt(pi)
                )
            assert abs(lost.trace() - prediction[case]["loss"]) < 1e-11
            assert abs(np.linalg.det(lost)) < 1e-14
            assert (
                abs(read.mixed(pair) ** 2 - prediction[case]["first_hand_squared"])
                < 1e-11
            )
