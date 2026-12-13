"""Separate price calibration, reversal, release and sensitivity checks."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import switch_action as t

DOC = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())


def test_fresh_charge_prediction():
    check(t.read(), DOC)

    def read(name):
        return json.loads((Path(t.__file__).with_name(name + ".json")).read_bytes())[
            "panels"
        ]

    ref, obs = read("charge_energy"), read("transition_clock")
    for key, tally in DOC["panels"].items():
        for parity, index in (("even", 0), ("odd", 3)):
            rec = tally[parity]
            assert (
                abs(rec["duration"] / 2 - ref[key]["duration_per_count"][index])
                < ref[key]["duration_radius"]
            )
            for first, second in rec["odd_by_switch"]:
                assert abs(2 * t.G * (second - first) - rec["work"]) < 1e-12
            for v in rec["visits"]:
                assert v["modulus"] > 0.75
                assert abs(v["marked"][0] - v["repeated"][0]) > 0.00118
                assert abs(v["direct"] - v["mean"]) < 1e-12
        assert abs(tally["phase_gap"] - ref[key]["phase_gap_per_sweep"]) < 1e-12
        for prediction, row in zip(
            tally["predictions"], obs[key]["comparisons"], strict=True
        ):
            contrast = row["plus"]["read"] - row["minus"]["read"]
            assert abs(prediction - contrast) < 1e-8
            assert prediction - row["duration_prediction"] > 0.0117


def test_controls():
    p = DOC["panels"]
    for first, rev in [("panel_00", "panel_10"), ("panel_01", "panel_11")]:
        for parity in ("even", "odd"):
            assert abs(p[first][parity]["work"] + p[rev][parity]["work"]) < 1e-12
            assert abs(p[first][parity]["work"]) > 0.0025
        assert abs(p[first]["correction"] - p[rev]["correction"]) < 1e-12
    for key in ("panel_06", "panel_08"):
        assert all(abs(p[key][x]["work"]) < 1e-12 for x in ("even", "odd"))
        assert p[key]["correction"] < -0.14


def test_resolution_and_common_offset():
    eps = 1e-6
    assert 4 * np.arcsin(92 * eps / 0.75) < 0.000491
    assert 0.135 * 23 * 0.000491 + 0.000783 < 0.00231
    for panel in DOC["panels"].values():
        s, _ = t.c.launch_floor.setup(panel["setting"])
        prices = (np.array(s.words) == 5).T @ s.electric / 2
        for odd, mode in enumerate(("even", "odd")):
            for v in panel[mode]["visits"]:
                d = (prices[v["leaf"]] - prices[0]) / 2
                w = np.hypot(t.G, d)
                assert w * w / abs(d) < 45 and 4 * np.sin(w) ** 2 >= 1
                assert (
                    abs(prices[3 - v["leaf"]] + 2 * t.G * odd - prices[0] - d - t.G) < 2
                )
                other = t.decode(
                    v["start"], v["repeated"], prices + 0.13, v["leaf"], odd
                )
                for name in ["mean", "angle"]:
                    assert abs(other[name] - v[name] - 0.13) < 1e-12
