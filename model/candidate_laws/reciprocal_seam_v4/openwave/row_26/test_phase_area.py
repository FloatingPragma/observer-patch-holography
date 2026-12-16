"""Blind check with independent synthetic fields and a change in cell size."""

import json
from itertools import combinations
import numpy as np

from . import phase_area as p


def test_nominal():
    data = json.loads(p.OUT.read_bytes())
    actual = p.report()
    assert actual["survey_measurement"] is None
    for key in ("guide_manifest", "survey_manifest", "k", "omega", "speed"):
        assert data[key] == actual[key]
    k, w, v, *_ = p.values()
    np.testing.assert_allclose(np.cos(w), (0.5 + 0.5 * np.cos(k)), atol=1e-13, rtol=0)
    np.testing.assert_allclose(v, 0.5 * np.sin(k) / np.sin(w), atol=1e-13, rtol=0)
    a = p.columns(k, w, v)
    for n in p.FIT:
        nominal = actual["nominal"][str(n)]
        design = p.system(n, a)
        for idx in combinations(range(6), n):
            assert abs(np.linalg.det(design[list(idx)])) > 1e-8
        for idx in combinations(range(6), n - 1):
            assert abs(np.linalg.det(design[list(idx), 1:])) > 0.04
        np.testing.assert_allclose(
            np.linalg.inv(design[p.FIT[n]])[0], nominal["weights"], rtol=0, atol=1e-10
        )
        assert (
            abs(nominal["determinant"] - data["nominal"][str(n)]["determinant"]) < 1e-8
        )
    for name, d in (("near", 1), ("far", 2)):
        assert abs(actual["native"][name]["length"] - d) < 1e-8
        assert abs(actual["native"][name]["held"]) < 1e-8


def test_predictions_and_controls():
    result = p.report()
    for obs in result["controls"].values():
        for ans in obs["inferred"].values():
            assert abs(ans - obs["physical"]) < 1e-5
        for arm in obs["inputs"].values():
            for n in ("four", "five"):
                assert abs(arm[n]["held"]) < 1e-8
                np.testing.assert_allclose(
                    arm[n]["parameters"][-3:],
                    [0.003, 0.0004, -0.002],
                    atol=1e-7,
                    rtol=0,
                )
    drift = result["drift"]
    assert abs(drift["physical"] - drift["inferred"]["four"]) > 1
    assert abs(drift["physical"] - drift["inferred"]["five"]) < 1e-5
    for key in p.radar.CHORDS:
        a = drift["inputs"][key]
        assert abs(a["four"]["held"]) > 0.001 and abs(a["five"]["held"]) < 1e-8
        for name in ("four", "five"):
            assert abs(result["spoiled"]["inputs"][key][name]["held"]) > 0.018
        # A simultaneous rescaling survives both estimators at all frequencies.
        c = p.radar.cases()
        for t in (0, 0.0001, 0.001):
            np.testing.assert_allclose(
                p.ray(t, c["hidden"], key, rescale=True),
                p.ray(t, c["motion"], key),
                rtol=0,
                atol=1e-12,
            )
    assert result["rescaled"]["physical"] > 95
    assert max(map(abs, result["rescaled"]["inferred"].values())) < 1e-5


def test_gains_and_perturbations():
    for n in p.FIT:
        gain = p.gains(n)
        echo = {k: np.sign(x) for k, x in gain["echo"].items()}
        phase = {k: np.zeros(6) for k in gain["half_phase"]}
        for k, x in phase.items():
            x[p.FIT[n]] = np.sign(gain["half_phase"][k])
        error = p.area_contrast(echo, phase, n)
        assert abs(error - gain["echo_gain"] - gain["half_phase_gain"]) < 1e-8
        assert error < (1707 if n == 4 else 3725)
