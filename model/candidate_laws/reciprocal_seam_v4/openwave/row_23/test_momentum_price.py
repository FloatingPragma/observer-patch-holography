"""Reconstruct each held two-probe response without using the three shared arms."""

import json
from math import acos, asin, sin, pi

import numpy as np

from . import momentum_price as m
from ...runner import CHARGE_THIRDS

DATA = json.loads(m.OUT.read_text())


def test_all_writes_and_dwell():
    model, ext, priority = m.book()
    assert priority[:9] == [14, 18, 17, 23, 22, 24, 16, 17, 3]
    assert len(set(m.TREE)) == len(set(sum(m.TREE, ()))) - 1
    exterior = {}
    for (i, j), price in ext.items():
        exterior[i] = exterior.get(i, 0) + price
        exterior[j] = exterior.get(j, 0) - price
    for flag, labels in enumerate(m.vertices(model)):
        for x, j in enumerate(labels):
            balance = exterior.copy()
            for (u, v), value in zip(m.TREE, model.fluxes[j], strict=True):
                balance[u] = balance.get(u, 0) + value
                balance[v] = balance.get(v, 0) - value
            wanted = {1: 1, m.PATH[x]: -3}
            for q, (a, b) in enumerate(m.PAIRS):
                target = b if (flag >> q) & 1 else a
                wanted[target] = 1
                assert model.words[j][model.owners.index(target)] == q + 1
            assert {i: v for i, v in balance.items() if v} == wanted
            assert all(
                CHARGE_THIRDS[c] == wanted.get(i, 0)
                for i, c in zip(model.owners, model.words[j], strict=True)
            )
            assert model.fluxes[j][11] == -2 - flag.bit_count()
    assert json.loads(json.dumps(m.read())) == DATA


def spin(detuning):
    axis = np.array([[-detuning / 2, -pi / 4], [-pi / 4, detuning / 2]])
    omega = np.hypot(detuning / 2, pi / 4)
    return np.cos(omega) * np.eye(2) - 1j * sin(omega) / omega * axis


def reduced(window, n, k, step):
    ray = np.eye(2)
    for t, enabled in enumerate(window):
        j = n * int(enabled)
        d = -j * step
        if t == 1:
            a, b, c, h = spin(d / 2 - step / 4).ravel()
            r = -np.exp(1j * k)
            mat = np.diag(np.exp([0.5j * d, -0.5j * d])) @ [[h, c / r], [b * r, a]]
        else:
            mat = spin(d / 2 + step / 4)
        ray = mat @ ray
        k -= d
    return ray


def test_pitch_forecasts_both_channels():
    # Use only the first single transfer and its launch. Reserve double moves,
    # other placements and the second launch as tests.
    train = DATA["trials"][0]

    def initial(data):
        return np.angle((5 * np.asarray(data["launch"]) / m.SCALE - 1) @ [1, 1j])

    step = m.estimate(train["settings"][0]["measured"])[0][1] - initial(train)
    assert abs(step - 1 / 9) < 1e-11
    for trial in DATA["trials"]:
        k = initial(trial)
        for record in trial["settings"]:
            window = record["window"]
            h = window.count("1")
            v, w, y = [reduced(window, n, k, step) for n in range(3)]
            forecast = v.conj().T @ y @ np.linalg.matrix_power(w.conj().T @ v, 2)
            price = 10 * h * step / 6
            for key, delta in (("measured", 0), ("altered", m.EXTRA * h)):
                report = record[key]
                assert np.all(np.array(report["cell_pass"]) == m.SCALE // 5)
                pitches, z, mixed = m.estimate(report)
                np.testing.assert_allclose(
                    pitches, k + h * step * np.array([0, 1, 1, 2]), atol=6e-11, rtol=0
                )
                for arm in z:
                    np.testing.assert_allclose(
                        arm @ arm.conj().T, np.eye(2), atol=1e-10, rtol=0
                    )
                np.testing.assert_allclose(
                    mixed, np.exp(-1j * (price + delta)) * forecast, atol=2e-10, rtol=0
                )
                if delta:
                    assert (
                        np.linalg.norm(mixed - np.exp(-1j * price) * forecast, 2)
                        > 0.00199
                    )
                recovered = -np.angle(np.linalg.det(mixed)) / 2
                assert abs(recovered - price - delta) < 1e-10
            if trial is train:
                split = acos(forecast.trace().real / 2)
                target = {
                    "100": 0.00260405,
                    "010": 0.00160701,
                    "001": 0.00035696,
                    "110": 0.00840602,
                    "111": 0.01462855,
                }
                assert abs(split - target[window]) < 5e-9


def test_resolution():
    eps = 1e-8
    assert asin(5 * np.sqrt(2) * eps) < 8 * eps
    # Diagonal matrix entries cost 10 sqrt(2) eps, off-diagonal up to 4 times that.
    assert np.sqrt(34) * 10 * np.sqrt(2) < 83
    assert (1 + 83 * eps) ** 3 - 1 < 250 * eps
    assert asin(250 * eps) < 251 * eps
