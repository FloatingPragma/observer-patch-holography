"""Independent joint-bit and price tests, retaining the backaction of the first cut."""

import json

import numpy as np
import pytest

from . import cross_lines as c


@pytest.fixture(scope="module")
def data():
    return c.setup()


def test_rank_and_receipt(data):
    _, a, y, z, _, _ = data
    report = c.report(data)
    stored = json.loads(c.OUT.read_bytes())
    assert set(report) == set(stored)
    for k, v in report.items():
        if k in ("plus", "minus"):
            for name in ("training", "forecast", "held"):
                np.testing.assert_allclose(v[name], stored[k][name], atol=2e-8, rtol=0)
        elif k in ("manifest", "homes", "sweeps", "held_sweep", "output", "epsilon"):
            assert stored[k] == v
        else:
            np.testing.assert_allclose(stored[k], v, atol=1e-9, rtol=0)
    assert report["cross_min"] > 0.0091 and report["min"] > 0.0074
    assert report["sin_cos_min"] > 0.621 and min(report["abs_cross"]) > 0.00729
    assert (
        max(report["score_bound"][:3]) < 3.2e-5 and report["score_bound"][3] < 0.00015
    )
    np.testing.assert_allclose(y @ np.linalg.pinv(a) @ a, y, atol=1e-12, rtol=0)
    for j in range(9, 17):
        assert np.linalg.matrix_rank(np.delete(a, j, 0)) == 15
    ratio = (z[:2, None].conj() * z[None, 2:]).ravel()
    start = a[9, 8:12] + 1j * a[9, 12:]
    np.testing.assert_allclose(
        a[9:, 8:12] + 1j * a[9:, 12:],
        start * ratio ** np.array(c.STOPS)[:, None],
        rtol=0,
        atol=1e-10,
    )


def test_delayed_copies(data):
    reg, _, _, _, v, g = data
    a, b, c0, d = [g.layer(k) for k in c.local.LAYERS]
    c1 = g.layer(reg["layers"][2])
    guard = np.repeat(g.data[3][:, 7] == 3, 5)
    dest = np.repeat(g.data[3][:, 8] == 3, 5)
    stored = json.loads(c.OUT.read_bytes())
    trials = []
    for sign, name in ((1, "plus"), (-1, "minus")):
        x = v @ np.array([1, 1j, sign, -1j * sign]) / 2
        expected = stored[name]
        for n in range(57):
            pre = b @ (a @ x)
            passing = guard * pre
            opened = c1 @ passing
            chance = np.linalg.norm(opened[dest]) ** 2
            if n in c.STOPS:
                assert abs(chance - expected["training"][9 + c.STOPS.index(n)]) < 2e-8
            if n == c.HOLD:
                parked = c0 @ passing
                state = d @ opened
                price = 0.0
                for layer in c.local.LAYERS:
                    price += abs(state) ** 2 @ g.y
                    for j in layer:
                        price += (
                            np.pi
                            / 8
                            * np.linalg.norm(state - g.gates[j][0] @ state) ** 2
                        )
                    state = g.layer(layer) @ state
                held = [
                    np.linalg.norm(passing) ** 2,
                    chance,
                    np.linalg.norm(parked[dest]) ** 2,
                    price,
                ]
                np.testing.assert_allclose(
                    held, expected["forecast"], atol=2e-8, rtol=0
                )
                copied = sum(
                    np.linalg.norm((c1 @ (passing * (dest == k)))[dest]) ** 2
                    for k in (0, 1)
                )
                trials.append([chance, held[2], price, copied])
            x = d @ (c0 @ pre)
    delta = np.abs(np.diff(trials, axis=0)[0])
    assert delta[0] > 0.0056 and delta[2] > 0.0015
    assert delta[1] < 1e-12 and delta[3] < 1e-12
    assert stored["plus"]["training"][:9] == stored["minus"]["training"][:9]
