"""Check the independent sign calibration, matrix completion and launch budgets."""

import json
from math import log, sqrt

import numpy as np

from . import experiment as e
from . import plane, read
from . import waiting as w


def overlap(a, b):
    return a[0] <= b[-1] and b[0] <= a[-1]


def test_measured_matrix():
    data = read.receipt()
    assert e.run() == data
    g, _, d, q = read.measurements(data)
    old = json.loads((e.c.HERE / "counts.json").read_text())
    u = np.array([r["reader"]["xyz"] for r in old["rows"]])
    ea = np.array(
        [[sqrt(64 / sum(h[2:])) + 2e-10 for h in r["signs"]] for r in old["rows"]]
    )
    predicted = u @ u.T
    delta = abs(u) @ ea.T + ea @ abs(u).T + ea @ ea.T
    assert np.all(g[:, :, 0] <= predicted + delta)
    assert np.all(g[:, :, 2] >= predicted - delta)
    ii = np.arange(8)
    assert np.all(g[ii, ii, 0] < 1 - 2 * d[:, 0])
    assert np.all(g[ii, ii, 2] > 1 - 2 * d[:, 2])
    assert all(q[k, 0] <= 0.5**k <= q[k, 2] for k in range(3))
    hist = np.array(data["clock"]["literal"])
    assert abs(hist @ np.arange(len(hist)) / hist.sum() - log(2)) < 0.005
    table = read.summary(data)
    for case in ("spatial", "chart"):
        result = table[case]
        assert result["radius"] < min(map(abs, result["eigen"]))
        assert result["fraction"] < 1
    assert table["chart"]["eigen"][0] < 0 < table["chart"]["eigen"][1]
    assert table["spatial"]["eigen"][0] > 0
    assert table["separation"] == [[21, 0], [10, 11]]
    assert table["fixed_control"] > 2
    z = read.geometry(data)
    for i in range(len(z)):
        assert z[i, i, 0] <= 1 <= z[i, i, 2]


def test_four_visits():
    # Arbitrary complex spinors, unrelated to the fitted pilots.
    rng = np.random.default_rng(188)
    z = rng.normal(size=(4, 17)) + 1j * rng.normal(size=(4, 17))
    z /= np.linalg.norm(z, axis=0)
    b = e.c.path.BASIS
    rates = np.mean([abs(z.T @ b.T @ m @ b @ z) ** 2 / 2 for m in e.middle()], axis=0)
    pauli = e.c.panel.sky.PAULI
    u = np.array(
        [np.sum(z.conj() * (np.kron(p, np.eye(2)) @ z), axis=0).real for p in pauli]
    )
    np.testing.assert_allclose(1 - 8 * rates, u.T @ u, rtol=0, atol=3e-12)


def test_waiting_and_controls():
    data = json.loads((e.HERE / "waiting.json").read_text())
    assert w.run() == data
    for item in data["rows"]:
        for label in ("both", "one"):
            rec = item[label]
            n, cost, left, remaining = rec["dyadic"][-1]
            assert n == w.CAP
            assert sum(rec["live"]) == left
            assert np.arange(1, n + 2) @ rec["live"] == remaining
            assert rec["started"] <= cost <= n * rec["started"]
    *regular, equal, reversed_case = w.report(data)
    for _, prediction, answer, control in regular:
        assert overlap(prediction, answer["scalar"])
        assert not overlap(prediction, control["scalar"])
    assert equal[2]["drift"][0] < 0 < equal[2]["drift"][1]
    assert reversed_case[2]["drift"][1] < 0
    assert reversed_case[1][0] > 1


def test_surface_to_depth():
    data = json.loads((e.HERE / "plane.json").read_text())
    assert plane.run() == data
    for i in (0, 2):
        a, b = data["Y"][i : i + 2]
        assert overlap(read.box(plane.N, a), 1 - read.box(plane.N, b)[::-1])
    for item in plane.analyse(data):
        assert overlap(item["measured"], item["surface"])
        for obs in item["offsets"]:
            assert overlap(obs["odd"], obs["plane_prediction"])
            assert overlap(obs["product"], obs["plane_prediction"])
            for pred, actual in zip(obs["predicted"], obs["observed"], strict=True):
                assert overlap(pred, actual)
            assert not overlap(obs["predicted"][0], obs["observed"][1])
        assert item["normal"][0] > item["offsets"][0]["odd"][2]
        assert item["offsets"][0]["odd"][0] > item["offsets"][1]["odd"][2]
