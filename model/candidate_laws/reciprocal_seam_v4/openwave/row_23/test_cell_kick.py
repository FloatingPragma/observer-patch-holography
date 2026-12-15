"""Check the uniformly tilted releases without using the guide's matrix evolution."""

import json
import numpy as np
from . import cell_kick as c

DATA = json.loads(c.OUT.read_bytes())
G = np.arcsin(np.sqrt(DATA["neutral"]))


def test_receipt():
    actual = c.read()
    for name in DATA:
        if name != "arms":
            assert actual[name] == DATA[name]
    for a, d in zip(actual["arms"], DATA["arms"], strict=True):
        edges = set()
        for i, j, _ in a["exterior"]:
            assert (j, i) not in edges
            edges.add((i, j))
        for name in ("f", "units", "placement", "exterior"):
            assert a[name] == d[name]
        np.testing.assert_allclose(a["sharp"], d["sharp"], rtol=0, atol=1e-12)
        for r, t in zip(a["flights"], d["flights"], strict=True):
            for key in r:
                np.testing.assert_allclose(r[key], t[key], rtol=0, atol=1e-12)


def pair(d):
    h = np.hypot(G, d / 2)
    return np.cos(h) * np.eye(2) + 1j * np.sin(h) / h * np.array(
        [[d / 2, G], [G, -d / 2]]
    )


def sweep(k, de, do):
    step = de + do
    z = -np.exp(1j * (k - step))
    b = pair(do)
    return (
        np.diag([1, np.exp(-1j * step)])
        @ np.array([[b[1, 1], b[1, 0] / z], [b[0, 1] * z, b[0, 0]]])
        @ pair(de)
    )


def mode(k, d):
    w, r = np.linalg.eig(sweep(k, d, -d))
    return r[:, np.argmin(w.imag)]


def current(pair):
    return 5 * (pair[1] - pair[0])


def test_held_predictions():
    for a in DATA["arms"]:
        de, do = c.increments(a["sharp"], G)
        step = de + do
        assert abs(step / (6 * a["units"]) - 1 / 108) < 1e-13
        (_, p, _), (_, r, _) = a["sharp"]
        assert p > 0.497 and r > 0.247
        d = de if a["placement"] == "odd" else -do
        for j, t in enumerate(a["flights"]):
            k = t["k"]
            out = k - 2 * step
            assert abs(t["analyser"] - out) < 1e-12
            for n, (x, y) in enumerate(t["fringes"]):
                assert x > 0.38
                pitch = 5 * x - 1 + 1j * (5 * y - 1)
                assert abs(pitch - np.exp(1j * (k - n * step))) < 1e-12
            z = sweep(k, de, do) @ mode(k, d)
            weight = abs(np.vdot(mode(out, d), z)) ** 2
            np.testing.assert_allclose(
                [weight, 1 - weight], 5 * np.array(t["orders"]), rtol=0, atol=1e-12
            )
            v = current(t["target"])
            assert (
                v * out > 0
                and current(t["source"]) * k > 0
                and current(t["driven"]) * k > 0
            )
            assert abs(current(t["transmitted"]) - weight * v) < 1e-12
            assert weight > 0.09 and (v * k < 0) == (j == 0)


def test_alias_and_placement_controls():
    for i, j in zip(DATA["arms"][::2], DATA["arms"][1::2], strict=True):
        for t, u in zip(i["flights"], j["flights"], strict=True):
            np.testing.assert_allclose(t["fringes"], u["fringes"], rtol=0, atol=1e-12)
            assert abs(t["orders"][0] - u["orders"][0]) > 6e-5
        for a in (i, j):
            de, do = c.increments(a["sharp"], G)
            assert max(abs(de), abs(do)) < 0.2
            # Even one extra turn in a local price severely suppresses exchange.
            assert G**2 / (G**2 + (np.pi - 0.1) ** 2) < 0.063
            (_, p, _), (_, r, _) = a["sharp"]
            assert min(p, r / p) > 0.49
            for detuning in (de, do):
                assert abs(pair(detuning + 2 * np.pi)[0, 1]) ** 2 < 0.063
            lifts = []
            for row in a["flights"]:
                k, out = row["k"], row["analyser"]
                delta = k - out + np.pi * (np.sign(k) - np.sign(out))
                assert abs(np.exp(1j * delta) - np.exp(2j * (de + do))) < 1e-12
                lifts.append(delta)
            assert abs(abs(lifts[0] - lifts[1]) - 2 * np.pi) < 1e-12
