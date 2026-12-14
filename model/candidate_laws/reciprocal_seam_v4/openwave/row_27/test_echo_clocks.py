"""Independent checks of the calibrated clocks and the signed flight."""

import json
import numpy as np
from scipy.linalg import expm

from . import echo_clocks as ec
from ...runner import check


def test_replay():
    data = ec.run()
    check(data, json.loads(ec.OUT.read_bytes()))
    assert data["inferred_proper_ratio"] is data["gravitational_bend"] is None
    for row in data["transfers"]:
        assert abs(row["forward"][0]) < 1e-12
        assert abs(row["forward"][1] - 2 / 27) < 1e-12
        np.testing.assert_allclose(row["echo"][:3], 0, atol=1e-12)
        np.testing.assert_allclose(
            row["echo"][3], np.array([0, 4, 2]) / 729, atol=1e-12, rtol=0
        )


def test_direct_product_and_uncertainty():
    data = json.loads(ec.OUT.read_bytes())
    _, g, _, _, _ = ec.cap_mix.chart_data()
    occ = np.zeros_like(g["omega"])
    low, high = data["two_bin_ratio_range"]
    for name, weights in [
        ("vacuum", [0] * 3),
        ("slow", [1, 0, 0]),
        ("three", [1 / 3] * 3),
    ]:
        occ[:3] = weights
        for site, ids in ec.REGIONS.items():
            ans = (
                data["vacuum"] if name == "vacuum" else data["stationary"][name]["gaps"]
            )
            m = ec.cap_mix.cap(g, ids)
            v = ec.conditional(m, occ)
            np.testing.assert_allclose(v[:2, 2:], 0, atol=1e-12)
            nu = np.sqrt(np.sort(np.linalg.eigvals(v[:2, :2] @ v[2:, 2:])))
            np.testing.assert_allclose(
                (nu - 0.5) / (nu + 0.5),
                np.exp(-np.array(ans[str(site)])),
                atol=1e-12,
                rtol=0,
            )
        if name != "vacuum":
            p = data["stationary"][name]["gaps"]
            b = data["vacuum"]
            for j in range(2):
                a, c, d, e = p["84"][j], p["346"][j], b["84"][j], b["346"][j]
                t = 0.0005
                if j == 0:
                    assert (a + t) * (e + t) / ((c - t) * (d - t)) < low**2
                else:
                    assert (a - t) * (e - t) / ((c + t) * (d + t)) > high**2
            for site in ("346", "84", "87"):
                ratios = data["stationary"][name]["local_ratios"][site]
                assert abs(ratios[0] - ratios[1]) > 0.001


def test_scalar_change_under_unknown_canonical_axes():
    k = np.array([5.0, 4.0])
    h = np.arange(16).reshape(4, 4) / 30
    s = expm(ec.cap_mix.symp(np.eye(4)) @ (h + h.T))
    for ratio in [1.0, 0.99, 1.01]:
        cov = np.diag(np.tile(0.5 / np.tanh(ratio * k / 2), 2))
        np.testing.assert_allclose(
            ec.frequencies(s @ cov @ s.T), ratio * k, rtol=0, atol=1e-10
        )


def test_two_independent_monotone_clocks():
    d = json.loads(ec.OUT.read_bytes())
    _, g, _, _, _ = ec.cap_mix.chart_data()
    assert min(np.diff(g["eigenvalues"][7:10])) > 0.07
    occ = np.zeros_like(g["omega"])
    # One unit and two units. Independent endpoint errors on all four local pairs.
    for n, key in enumerate(["ninth", "ninth_twice"], 1):
        occ[8] = n
        k = ec.readings(g, occ)
        b = d["vacuum"]
        eps = 0.0005
        lo = min((k["84"] - eps) / (np.array(b["84"]) + eps))
        hi = max((k["346"] + eps) / (np.array(b["346"]) - eps))
        assert lo / hi > d["uncertain_emissions_and_receptions"][1]
        assert d["stationary"][key]["envelope"][0] > lo / hi > 1.00175
