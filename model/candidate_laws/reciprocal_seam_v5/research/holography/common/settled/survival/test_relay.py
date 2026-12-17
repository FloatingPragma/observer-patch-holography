"""Check the continuation law separately from its measured geometry."""

import itertools
import json
from math import cos, pi, sin

import numpy as np

from ..journey.test_readings import assert_same
from . import relay as r


def test_integer_windows():
    for n in range(3, 8):
        for depth in range(5):
            h = r.completions(n, depth)
            for i in range(1, n):
                count = sum(
                    all(0 < x < n for x in itertools.accumulate(word, initial=i))
                    for word in itertools.product([-1, 0, 0, 1], repeat=depth)
                )
                assert h[i] == count
    out = r.relay(12)
    a = out["bulk"][:, None] * out["q"]
    assert np.max(abs(a - a.T)) < 1e-13
    assert np.max(abs(out["q"].sum(axis=1) - 1)) < 1e-13
    assert np.all(out["accept"] < 0.02)
    assert np.all(out["accept"] > 0)
    G = out["visits"]
    size = out["stop"] - 1
    assert np.max(abs(G - np.eye(size) - G @ out["q"][:size, :size])) < 1e-12


def test_response_over_held_profiles():
    for n in (12, 24, 48):
        s = pi / n
        factor = sin(s) / s
        p = r.relay(n)
        k = p["stop"]
        assert abs(p["loss"] - (1 - cos(s)) / 2) < 1e-13
        u = np.sin(s * np.arange(1, n))
        assert max(abs(p["bulk"] - 2 * u**2 / n)) < 2e-13
        # Inject with every possible origin and an arbitrary signed mixture.
        for signed in [*np.eye(k - 1), np.sin(np.arange(k - 1) * 2.13)]:
            H = (signed @ p["visits"]) * p["loss"] / (r.K * p["bulk"][: k - 1])
            F = -2 / np.tan(s * np.arange(1, k + 1))
            m = -np.diff(np.r_[H, 0]) / np.diff(F)
            assert np.max(abs(m - factor * signed.cumsum())) < 5e-11
        fixed = r.profiles(n, (1, -1))["m"]
        assert np.max(abs(fixed[n // 2 - 1 :])) < 1e-10
        paid = r.profiles(n, (1, 1), "count")["m"]
        assert abs(paid[-1] - factor * r.K) < 2e-11


def test_control_and_replay():
    saved = json.loads((r.HERE / "relay.json").read_text())
    assert_same(r.run(), saved)
    sine = sin(pi / r.N) / (pi / r.N)
    for key, expected in [("transfer", 0.0), ("load", 1.0)]:
        item = saved["channels"][key]
        for idx, (name, truth) in enumerate([("inside", 0.5), ("outside", expected)]):
            lo, hi = item[name]["limits"]
            assert lo < item[name]["raw"] < hi
            assert lo < sine * truth < hi
            assert abs(item["source"][name] - truth) < item["source"]["width_per_label"]
            for mode, trial in item["controls"].items():
                if mode == "primary":
                    assert abs(trial[idx] - sine * truth) < 1e-11
                elif key == "load":
                    assert not lo <= trial[idx] <= hi
        for i, b in item["sites"].items():
            for setting in ("negative", "positive"):
                w = b[setting]
                assert (
                    sum(w["answers"])
                    == sum(sum(t["visits"]) for t in w["source"])
                    + saved["independent"]["station"][i]["reference"]
                )
                assert (
                    abs(w["admission"] - sum(w["answers"][:2]) / sum(w["answers"]))
                    < 1e-13
                )
    assert saved["exception_bound"] < 1.4e-8
