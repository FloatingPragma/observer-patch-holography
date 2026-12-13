"""Independent checks of switch work, low-line loss, and all stationary labels."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags, eye
from scipy.sparse.linalg import expm_multiply

from . import nine_cycle as c
from . import nine_native as native


def receipt(mod):
    return json.loads(Path(mod.__file__).with_suffix(".json").read_text())


D = receipt(c)
U = D["unit"]


def test_meter_and_switches():
    c.verify(c.read(), D)
    assert U == 10**9 and D["angle_denominator"] == 24
    assert D["active"] == [[6, 2], [7, 1, 5], [4, 0], [3]]
    assert 2e-4 * (45 / 108 + np.pi / 2) < 0.0004
    initial = np.array(D["initial"]) / U
    outcomes = {}
    for r in D["pulses"]:
        endpoint = (np.array(r["final"]) / U - initial) @ [9 / 108, 36 / 108, np.pi / 2]
        outcomes[r["sign"]] = endpoint
        work = np.zeros(2)
        for i, row in enumerate(r["switches"]):
            probs = np.array(row) / U
            count = len(D["active"][i])
            work += np.pi / 2 * (probs[count:].sum(0) - probs[:count].sum(0))
        np.testing.assert_allclose(work, endpoint, atol=2e-8, rtol=0)
        if r["sign"] == 0:
            assert max(abs(endpoint)) == 0
        elif r["sign"] == 1:
            assert np.all(endpoint + 0.0004 < [-0.0234, -0.0405])
        else:
            assert np.all(endpoint - 0.0004 > [0.0551, 0.0664])
        assert r["layout"] == D["pulses"][0]["layout"]
        assert r["triples"] == D["pulses"][0]["triples"]
        assert min(np.array(r["triples"]) - np.array(r["layout"]) / 2) / U > 0.2089

    assert np.all((outcomes[-1] - outcomes[1]) / 2 - 0.0004 > [0.0393, 0.0534])


def test_loss_and_stationary_duration():
    h, s = receipt(c.n), receipt(c.nine_split)
    assert D["bins"] == [-6, -3, -2, 0, 1, 2]
    assert 4 * 172 / 108 + 8 * np.pi / 2 < 19
    assert 2 * 6e-5 + (6e-5) ** 2 < 0.00013
    for i, name in enumerate(("N", "P")):
        amp = (
            np.exp(1j * c.THETA * np.array(D["bins"])) @ np.array(D["field"])[:, i] / U
        )
        loss = 1 - abs(amp) ** 2
        f0, f1 = np.array(h[name]["duration"]) / U
        assert (loss - 0.00013) * (f1 - 0.001 - f0 - 0.0001) > [0.0157, 0.0592][i]
        cap = f0 + 0.0001 + (loss + 0.00013) * (19 - f0 - 0.0001)
        floor = min(
            row["least"] * 32 / s["unit"]
            for block in s[name]
            for row in block["sectors"]
        )
        assert cap < [3.861, 3.899][i] < floor - 2e-6


def test_every_line_and_one_coherent_countercontrol():
    g = c.n.s.Guide()
    start = c.nine_release.launches()
    for i, companion in enumerate((4, 5)):
        ids = np.repeat(g.data[0][:, 9] == companion, 5)
        a, b, d, e = [g.layer(row)[ids][:, ids] for row in c.n.LAYERS]
        u = e @ d @ b @ a
        m = (0.5 - 0.1355j) * u
        _, v = eigh((m + m.conj().T).toarray(), driver="evd")
        assert np.max(abs((u @ v) - v * np.einsum("ij,ij->j", v.conj(), u @ v))) < 1e-8
        x = start[ids, i]
        f = np.repeat(g.data[-1][:, 1], 5)[ids]
        p = np.exp(1j * c.THETA * f)
        vf = v.conj().T
        plus, minus = vf @ (p * x), vf @ (p.conj() * x)
        assert np.sum(abs(abs(plus) ** 2 - abs(minus) ** 2)) < 1e-8
        # Coherently offset the launch. The opposite pulse now exactly undoes it.
        assert abs(np.vdot(x, p * p * x)) ** 2 < 0.9
        assert abs(np.vdot(x, p.conj() * p * x)) ** 2 > 0.999999
        assert np.max(abs(u @ x - np.vdot(x, u @ x) * x)) < 1e-10


def test_full_generator():
    """Use 113,400 words with every colour order, including both readings of each cut."""
    s, order, _, fields, bank = native.full(D)
    x = bank[:, :2].copy()
    identity = eye(len(x), format="csr")
    prices = []
    for layer in s.layers:
        h = diags(s.electric, format="csr")
        for j in layer:
            if order[j] != 8:
                h = h + native.dynamics.RATE * (identity - identity[s.swaps[j]])
        prices.append(h)
    phase = np.exp(1j * c.THETA * fields[:, 1, None])
    initial = np.sum(x.conj() * (prices[0] @ x), axis=0).real
    y = np.column_stack((x * phase, x * phase.conj()))
    for h in prices:
        y = expm_multiply(-1j * h, y)
    for r, z in zip(D["pulses"][1:], np.hsplit(y, 2), strict=True):
        work = np.sum(z.conj() * (prices[0] @ z), axis=0).real - initial
        expected = (
            (np.array(r["final"]) - D["initial"]) @ [9 / 108, 36 / 108, np.pi / 2] / U
        )
        np.testing.assert_allclose(work, expected, rtol=0, atol=5e-9)
