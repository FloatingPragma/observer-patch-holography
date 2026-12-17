"""Audit every held projection using a separate detector implementation."""

import json
from math import isclose, log

import numpy as np
from scipy.special import entr

from .. import compare, shells
from ..propagation import balls
from . import check, issue


def saved():
    return json.loads((check.HERE / "measured.json").read_text())


def test_interval_readings():
    file = json.loads((check.HERE / "issued.json").read_text())
    assert issue.issue() == file
    assert check.read() == saved()
    s = saved()["summary"]
    assert [s[k]["below6"] for k in ("in", "out")] == [29, 84]
    assert [s[k]["positive6"] for k in ("in", "out")] == [0, 0]
    assert [s[k]["below5"] for k in ("in", "out")] == [29, 80]
    assert min(x["min_uniform_error"] for x in saved()["readings"]) > 0.01416196


def test_native_terminal_observations():
    reg, words, _, _ = compare.sharp.replay()
    net = balls.response.tree(reg)
    # Both new layers are held fixed relative to the old seven-home cut.
    old = set(compare.sites_at(issue.RADII[3]))
    for extra, added in zip(issue.EXTRA, ({785}, {785, 787}), strict=True):
        assert old | added == set(compare.sites_at(extra))
    for row in saved()["readings"]:
        h, j, side, n, i, k, d = row["case"]
        a, b = [balls.registered(net, h, j, words[t])[n - 1] for t in (i, k)]
        for r, z in zip(issue.RADII, row["s"], strict=True):
            subset = compare.sites_at(r)
            keep = np.array([(x in subset) == (side == "in") for x in net["sites"]])

            def entropy(t, a=a, b=b, keep=keep):
                m = (1 - t) * a + t * b
                return entr(m[keep]).sum() + entr(m[~keep].sum())

            p = (d - 1) / (2 * d - 1)
            eps = 1e-5
            assert abs((entropy(p + eps) - entropy(p - eps)) / (2 * eps) - z) < 2e-9


def test_archive_and_synthetic():
    [s] = [z for z in saved()["readings"] if 340 in z["case"]]
    assert s["case"] == [1118, -4, "out", 21, 346, 340, 4]
    assert s["s"][4] < s["s"][3] and s["min_uniform_error"] > 0.09
    a, b = map(float, issue.RADII[2:4])

    def law(r):
        return 0.8 * (r - 0.4 / r)

    for t in map(float, issue.EXTRA):
        assert isclose(issue.forecast(a, b, law(a), law(b), t), law(t))
    # An added shell outside the old region breaks compact extrapolation
    # while retaining positivity on all six cuts.
    radii = list(map(float, issue.RADII))
    s = [0.2 * r + log(2) * max(0.0, r - 1.8**2 / r) for r in radii]
    assert s[-1] > issue.forecast(a, b, s[2], s[3], radii[-1])
    assert shells.fit(radii, s)[0] < 1e-12
