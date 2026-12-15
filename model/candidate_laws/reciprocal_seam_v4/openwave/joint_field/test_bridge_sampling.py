"""Held continuous experiments, bridge consistency and an exact integer alias."""

import json
from math import exp, pi, sin, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

from . import bridge_sampling as b

DATA = json.loads(b.OUT.read_bytes())


def test_bridge_preparations_and_tomography():
    s = b.first.source
    chart = s.sphere_chart(f"level1-seed{s.SEED}", "registered", *s.archive(1))
    graph = nx.Graph(chart.seams)
    assert chart.bridge(chart.index[0, 16])
    for row in DATA["bridge"]:
        a, tip = row["edge"]
        # Route each charge to 0 and check every exterior divergence explicitly.
        charges = np.zeros(80, int)
        charges[a], charges[12] = -3, row["charge12"]
        charges[1 : 4 - charges[12]] = 1
        flux = np.zeros(len(chart.seams), int)
        for site, charge in enumerate(charges):
            if charge:
                path = nx.shortest_path(graph, site, 0)
                for u, v in zip(path, path[1:], strict=False):
                    flux[chart.index[min(u, v), max(u, v)]] += charge * (
                        1 if u < v else -1
                    )
        origin = chart.index[0, 16]
        assert flux[origin] * (1 if a == 0 else -1) == row["x"]
        for k in [0, 1]:
            div = chart.divergence(flux.tolist())
            assert all(div.get(i, 0) == q for i, q in enumerate(charges))
            charges[a], charges[tip] = charges[tip], charges[a]
            flux[origin] += (1 - 2 * k) * (3 if a == 0 else -3)

        x = row["x"]
        d = (x + 1.5) / 36
        h = np.array([[-d, -pi / 4], [-pi / 4, d]])
        assert row["address"][0] > 0.49
        np.testing.assert_allclose(b.recover(row["address"]), expm(-1j * h), atol=2e-15)


def test_predictions_from_integer_trials_only():
    fresh = b.report()
    for ref, new in zip(DATA["bridge"], fresh["bridge"], strict=True):
        np.testing.assert_allclose(ref["address"], new["address"], atol=2e-14, rtol=0)
    path = Path(b.first.__file__).with_suffix(".json")
    actual = json.loads(path.read_bytes())["records"]
    assert fresh["calibration_sha256"] == DATA["calibration_sha256"]
    for trial, new, held in zip(DATA["trials"], fresh["trials"], actual, strict=True):
        assert trial["mu"] == new["mu"] == held["mean"]
        for key in ("interpolation", "with_noise"):
            np.testing.assert_allclose(trial[key], new[key], rtol=2e-12)
        assert np.all(np.array(new["interpolation"]) < [5e-8, 3e-8])
        assert np.all(np.array(new["with_noise"]) < [3.3e-5, 1.7e-5])
        for name, other in [("sharp", "other"), ("strict", "plus")]:
            a, c = (held["readings"][key] for key in (name, other))
            expected = [a["lower_at_11"], (a["signed_change"] - c["signed_change"]) / 2]
            y = np.array(new["predicted"][name])
            np.testing.assert_allclose(y, trial["predicted"][name], rtol=0, atol=2e-12)
            assert np.all(abs(y - expected) < new["interpolation"])


def test_reversible_integer_alias_in_continuous_field():
    var = DATA["continuous_variance"]

    def rate(x):
        return pi / 4 * (1 + sin(pi * x) ** 2)

    def integrand(x):
        g = rate(x)
        d = (x + 1.5) / 36
        w = sqrt(g**2 + d**2)
        return (g * sin(w) / w) ** 2 * exp(-(x**2) / (2 * var)) / sqrt(2 * pi * var)

    assert all(rate(x) == pi / 4 for x in b.NODES)
    for x in [0.1, 0.36, 1.5]:
        assert abs(rate(-x - 3) - rate(x)) < 1e-14
    val = sum(quad(integrand, i, i + 1, epsabs=1e-14)[0] for i in range(-24, 24))
    assert 0.745 < DATA["nonlinear_sharp_lower_mu_zero"] < val < 0.86
