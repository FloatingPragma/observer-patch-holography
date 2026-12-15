"""Predict all two-probe readings from the two early home counts alone."""

from itertools import product
import json

import numpy as np
from scipy.linalg import expm

from . import alternating_price as a

DATA = json.loads(a.OUT.read_bytes())


def forecast(home, spacing, slots):
    t1, t2 = np.array(home) / a.UNIT
    w = np.arccos(np.sqrt(t2 / (4 * t1)))
    c = 2 * t1 / np.sin(w) ** 2 - 1
    s = np.sqrt(1 - c * c)
    # Spectral gauge at home, arbitrary high-line sign, no one-probe phases.
    idle = np.diag(np.exp(1j * w * np.array([1, -1])))
    kick = np.cos(w) * a.ONE + 1j * np.sin(w) * (c * a.Z + s * a.X)
    arms = []
    for bits in product((0, 1), repeat=2):
        v = np.array([1, 0])
        for k in range(slots):
            v = (kick if bits[k % 2] else idle) @ v
            for _ in range(spacing - 1):
                v = idle @ v
        arms.append(v)
    o, r, p, t = arms
    pa, rb = np.vdot(o, p), np.vdot(o, r)
    ha, hb = np.exp(-1j * np.angle([pa, rb]))
    xx = 0.5 * (ha * hb * np.vdot(o, t) + ha * hb.conj() * np.vdot(r, p)).real
    yz = 0.5 * (ha * (pa - np.vdot(r, t))).imag
    phase = np.angle(np.vdot(r, t) / pa)
    return np.array(
        [xx, yz, xx + abs(yz), phase, np.mean(abs(np.array(arms)[:, 1]) ** 2)]
    )


def test_held_forecasts_and_clocks():
    live = json.loads(json.dumps(a.read()))
    saved = json.loads(a.OUT.read_bytes())
    for key in ("rows", "home"):
        fresh, old = live.pop(key), saved.pop(key)
        if key == "home":
            np.testing.assert_allclose(fresh, old, rtol=0, atol=2)
            continue
        assert len(fresh) == len(old) == 18
        for x, y in zip(fresh, old, strict=True):
            for detector in ("ports", "plus", "high"):
                np.testing.assert_allclose(
                    x.pop(detector), y.pop(detector), rtol=0, atol=16
                )
            assert x == y
    assert live == saved
    for row in DATA["rows"]:
        predicted = forecast(DATA["home"], row["spacing"], row["slots"])
        np.testing.assert_allclose(a.scores(row), predicted, atol=1e-8, rtol=0)
        port = 2 * np.asarray(row["ports"]) / a.UNIT - 1
        assert min(np.linalg.norm(port, axis=1)) > 0.999
        xx, yz, witness, phase, high = a.scores(row)
        if row["slots"] == 2:
            assert witness < 1 and abs(phase) < 1e-10
        else:
            assert witness > 1.00030 and high < 0.00049
            assert np.sign(phase) == -np.sign(yz) == (-1 if row["spacing"] == 3 else 1)


def test_net_switch_prices_and_matched_mixture():
    h = a.m.chamber(-1, 4)
    gap = np.diff(np.linalg.eigvalsh(h[0]))[0]
    # Independently sum the changing electric squares at the booked boundaries.
    turns = np.array([expm(-1j * p) for p in h[:3]])
    delta = np.diagonal(h[:3] - h[0], axis1=1, axis2=2)
    readings = []
    for row in DATA["rows"]:
        if row["slots"] != 2048 or row["length"] != 4:
            continue
        q = row["spacing"]
        wait = np.linalg.matrix_power(turns[0], q - 1)
        v = np.tile(np.linalg.eigh(h[0])[1][:, 0], (4, 1))
        cost = 0.0
        for k in range(row["slots"]):
            j = [0, 1, 0, 1] if k % 2 else [0, 0, 2, 2]
            y = np.einsum("nij,nj->ni", turns[j], v)
            cost += np.sum((abs(v) ** 2 - abs(y) ** 2) * delta[j]) / 4
            v = y @ wait.T
        measured = a.scores(row)
        assert abs(cost - gap * measured[-1]) < 2e-10
        readings.append(measured)
    one, three, five = readings
    weight = (three[-1] - one[-1]) / (five[-1] - one[-1])
    assert 0.24 < weight < 0.25
    # Mix actual sign probabilities. No phase or absolute value is averaged.
    pair = (1 - weight) * one[:2] + weight * five[:2]
    assert pair[1] < -0.298 and three[1] > 0.298
    assert pair[0] - pair[1] > 1.198 and three[0] + three[1] > 1.198


def test_dephase_controller_without_changing_work():
    arms = a.visits(a.m.chamber(-1, 4), 3, 2048)
    # Incoherent A choices have identical occupation probabilities on every arm.
    rho = arms @ arms.conj().T / 4
    dephased = rho * np.kron(a.ONE, np.ones((2, 2)))
    np.testing.assert_allclose(np.diag(rho), np.diag(dephased), rtol=0, atol=1e-14)
    for op in a.OBS:
        assert abs(np.trace(op @ dephased)) < 1e-14
    assert abs(np.mean(abs(arms[:, 1]) ** 2) - 0.0001341324) < 1e-9
