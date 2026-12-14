"""Compare full entropies and the strongest positive local interpretation."""

import json
from pathlib import Path

import numpy as np

from . import smooth_cap as c
from .test_cap_mix import entropy

REF = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def test_stationary_covariance_and_entropy():
    actual = c.read()
    assert actual["source"] == REF["source"]
    assert actual["cap_mix_sha256"] == REF["cap_mix_sha256"]
    _, g, r, _, w = c.cm.chart_data()
    for i, price in enumerate(REF["prices"]):
        k = g["eigenvalues"][i]
        u = np.eye(len(w))[:, [i, i + len(w) // 2]]
        assert abs(np.sum(w @ (u**2)) / 2 - price) < 1e-11
        # Native free electric then magnetic in centred, whitened axes.
        t = np.array([[1 - k / 18, price / 3], [-price / 3, 1 - k / 18]])
        np.testing.assert_allclose(t @ t.T, np.eye(2), atol=1e-13)
    for i, row in enumerate(REF["caps"]):
        fresh = actual["caps"][i]
        assert fresh["faces"] == row["faces"]
        m = c.cm.cap(g, row["faces"])
        v = m @ m.T / 2
        for j, slope in enumerate(row["slopes"]):
            assert abs(fresh["slopes"][j] - slope) < 1e-9
            d = m[:, [j, j + len(w) // 2]]
            h = 2e-5 * d @ d.T
            direct = (-3 * entropy(v) + 4 * entropy(v + h) - entropy(v + 2 * h)) / 4e-5
            assert abs(direct - slope) < 1e-7
        for x, y in zip(
            row["endpoints_and_nominal"], fresh["endpoints_and_nominal"], strict=True
        ):
            for key, value in x.items():
                assert abs(value - y[key]) < 1e-8
        assert abs(row["slow_ratio"] - fresh["slow_ratio"]) < 1e-8
        assert min(r[~(r < row["endpoints_and_nominal"][1]["angle"])]) > max(
            r[row["faces"]]
        )
    for name, prices in REF["local_prices"].items():
        np.testing.assert_allclose(
            actual["local_prices"][name], prices, rtol=0, atol=1e-10
        )


def test_positive_faces_and_full_radius_windows():
    caps = REF["caps"]
    r = caps[1]
    assert len(r["faces"]) == 3
    e = np.array([REF["local_prices"][str(j)] for j in r["faces"]])
    assert min((e[:, 0] - 1e-6) / (e.mean(1) + 1e-6)) > 0.73
    assert (r["slopes"][0] + 1e-6) / (np.mean(r["slopes"]) - 1e-6) < 0.23
    for row in caps[1:]:
        window = row["endpoints_and_nominal"]
        lo, _, hi = [x["triplet_over_faces"] for x in window]
        assert lo > 1 > hi
        ends = [x["predicted_slow_ratio"] for x in window]
        assert (
            row["slow_ratio"] < min(ends) - 0.04 or row["slow_ratio"] > max(ends) + 0.04
        )
    assert caps[2]["endpoints_and_nominal"][2]["triplet_over_uniform"] > 1.223
    assert caps[4]["endpoints_and_nominal"][0]["triplet_over_uniform"] < 1.213


def test_shell_and_radius_control():
    angles = np.array(
        [[p["angle"] for p in row["endpoints_and_nominal"]] for row in REF["caps"]]
    )
    slopes = np.mean([row["slopes"] for row in REF["caps"]], axis=1)

    def intervals(a):
        y = slopes * np.sin(a) / (REF["scale"] * np.mean(REF["prices"]))
        return np.diff(np.r_[0, y]) / np.diff(np.r_[0, 1 - np.cos(a)])

    q = intervals(angles[:, 1])
    assert q[2] > 0.0239 and q[3] < 0.0144 and q[4] > 0.0286
    alternative = np.array([0.1423, 0.1573, 0.232, 0.2789, 0.3406])
    assert (angles[:, 0] < alternative).all() and (alternative < angles[:, 2]).all()
    u = intervals(alternative)
    assert u[0] > 0 and min(np.diff(u)) > 0.001 and u[-1] < 1
