"""The guide comparison from integer layouts and an explicit two-copy circuit."""

import json
from pathlib import Path

import numpy as np

from . import odd_blank as m


def test_receipt():
    data = m.read()
    assert json.loads(Path(m.__file__).with_suffix(".json").read_bytes()) == data
    assert data["link"] == [1557804864, 1557804352]
    assert m.bounds("N") == (12, 172)
    assert m.bounds("P") == (11, 199)
    for side, count in (("N", 1260), ("P", 840)):
        pairs = list(m.prices(side))
        assert len(pairs) == count
        assert sorted(pairs) == sorted((b, a) for a, b in pairs)
        for row in data[side]:
            assert row["gap_lower"] > 0.0015 and row["odd_residual"] < 4.1e-6
            assert row["sign_only_control"] > 0.00033
    first, second = data["N"]
    assert first["work"][0] > 0.000082 and second["work"][0] > 0.000448
    assert data["P"][1]["work"][0] > 0.000110
    assert data["P"][0]["work"][0] < 0 < data["P"][0]["work"][1]
    # Nonoverlapping even at the held angle. No split energy used to fix k.
    assert first["held_work"][1] < 0.000267 < 0.000316 < second["held_work"][0]


def test_real_guide_held_complement():
    data = json.loads(m.RAW.read_bytes())
    for side in ("N", "P"):
        for j in range(2):
            row = data[side][3][0]
            unit = data["unit"]
            p = row["gap"][j] / unit
            mu, v, u = [row["field"][j + k] / unit for k in (0, 4, 8)]
            # Prediction before consulting U. Recheck via the independently
            # normalized paid-gap no-answer reading on the first line.
            assert abs(mu - v - u) < 2e-10
            if not j:
                old = json.loads((m.RAW.parent / "paid_gap.json").read_bytes())[side][3]
                assert abs((1 - p) * old["visits"][0][0][1] - (mu - v)) < 2e-10


def test_direct_small_circuit():
    # Independent noncommuting example. The work contains an electric part
    # not commuting with O. S commutes with the electric part.
    x = np.array([1 + 1j, 3, -2j]) / np.sqrt(15)
    s = np.diag([1, 0, 0])
    w = np.eye(3)[[1, 0, 2]]
    o = (np.eye(3) - w) / 2
    electric = np.diag([0.44, 0.11, 0.19])
    price = electric + np.pi / 2 * o
    projector = np.outer(x, x.conj())

    def d(q, b):
        return 2 * (np.vdot(q @ x, b @ x) - np.vdot(x, q @ x) * np.vdot(x, b @ x)).real

    k = d(s, o) / d(o, o)
    assert 0 < abs(k) < 1

    def output(t, angle, mark=False):
        rho = np.zeros((3, 3), complex)
        for q, scale in ((s, 1), (o, -k)):
            v = q @ x
            for sign in (-1, 1):
                pieces = [x - v, -1j * sign * v]
                donors = pieces if mark else [sum(pieces)]
                for y in donors:
                    z = np.outer(x, y)
                    for pulse in (-1, 1):
                        joint = (
                            np.cos(angle) * z + 1j * pulse * sign * np.sin(angle) * z.T
                        )
                        rho += (1 + 2 * t * scale * pulse) / 8 * joint @ joint.conj().T
        return rho

    for angle in (np.pi / 4, np.pi / 8):
        plus, minus = [output(t, angle) for t in (0.5, -0.5)]
        delta = plus - minus
        assert abs(np.trace(plus) - 1) < 1e-14
        for b in (s, o, price, projector):
            expected = np.sin(2 * angle) * (d(s, b) - k * d(o, b)) / 2
            assert abs(np.trace(delta @ b) - expected) < 1e-14
        assert abs(np.trace(delta @ o)) < 1e-14
        assert abs(np.trace(delta @ price)) > 0.01
        assert abs(np.trace(delta @ projector)) < 1e-14
        assert (
            np.linalg.norm(output(0.5, angle, True) - output(-0.5, angle, True)) < 1e-14
        )
        mean = (plus + minus) / 2
        h = np.sin(angle) ** 2 / 4
        assert (
            abs(
                np.trace(mean @ electric)
                - np.vdot(x, ((1 - h) * electric + h * w @ electric @ w) @ x)
            )
            < 1e-14
        )
