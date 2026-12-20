"""Instrument, conditioning and separation of the loop holdout."""

import json
from math import pi, sqrt

import numpy as np
import pytest

from . import ruler


def test_delivery_and_global_bounds():
    actual = ruler.report()
    old = json.loads(ruler.OUTPUT.read_text())
    for k in ("receipt", "data", "words", "arm", "gains_8_18"):
        assert actual[k] == old[k]
    fit = actual["fit"]
    assert np.max(fit["max_residuals"]) < 1e-11
    assert fit["no_kick_max"] > 1
    assert fit["no_drift_max"] > 0.45
    for key, answer in (("kick", 1 / 3), ("drift", 1 / 3), ("product", 1 / 9)):
        name = key + "_bounds"
        lo, hi = fit[name]
        assert lo < answer < hi and hi - lo < 1e-7
        assert [lo, hi] == pytest.approx(old["fit"][name], rel=0, abs=3e-9)
    assert actual["lower"]["chord"] > 1.451168
    assert actual["upper"]["chord"] < 1.451169
    for measured, stored in zip(actual["loop_holdout"], old["loop_holdout"], strict=True):
        assert measured == pytest.approx(stored, abs=1e-9)
        assert measured["count"] == 48
    assert actual["no_drift_loop_chi2_write2"] < actual["loop_holdout"][1]["chi2"]
    # Independent area calculation from twenty equilateral primal triangles.
    ell = sqrt(6)
    area = 20 * sqrt(3) * ell**2 / 4
    assert 4 * pi * actual["lengths_per_period"]["radius"] ** 2 == pytest.approx(area)


def test_matched_word_and_price():
    info, t = ruler.record()
    mesh = ruler.reader.layout(info)
    words = ruler.front._words(info)[:2]
    gain = ruler.matched(mesh, words, t["lab"])
    assert words[0, 8, 1] == 58 and words[0, 18, 0] == 22
    assert t["lab"][0, 8, 1] == 18 and t["lab"][0, 18, 0] == 8
    _, m = ruler.decode(mesh, gain, t["lo"], t["hi"], t["close"])
    # Rearrange the radial price as a squared-distance balance on every seam.
    before = np.stack([np.zeros_like(m[0]), m[0]])
    x = (t["lo"] + t["hi"]) / 2 - before
    z = (t["lo"] - t["hi"]) / 2
    radius2 = x**2 + z**2
    spent = radius2 * (1 - ((t["close"] - m) / x) ** 2) + 1 + 2 * abs(before)
    np.testing.assert_allclose(
        spent, (before + gain) ** 2 - before**2, rtol=0, atol=1e-10
    )
    damaged = words.copy()
    damaged[0, 18, 0] = 40
    with pytest.raises(ValueError, match="asymmetric"):
        ruler.matched(mesh, damaged, t["lab"])


def test_no_noise_or_hand_input_to_fit():
    info, t = ruler.record()
    mesh = ruler.reader.layout(info)
    gain = ruler.matched(mesh, ruler.front._words(info)[:2], t["lab"])
    opening, m = ruler.decode(mesh, gain, t["lo"], t["hi"], t["close"])
    fit, predictions = ruler.fit(mesh, gain, opening, m)
    # Independent Taylor expansion on the recovered generator.
    first, force = ruler.reader.loops_and_gradient(mesh, opening)
    E = gain[0, :, None, None] * ruler.reader.Y - fit["b"] * force
    U = opening @ ruler.reader.drift(E * (fit["d"] / ruler.reader.H))
    second, _ = ruler.reader.loops_and_gradient(mesh, U)
    np.testing.assert_allclose(predictions, [first, second], rtol=0, atol=2e-11)
    # A damaged second close must fail rather than silently returning a ruler.
    m[1, 23] += 0.1
    with pytest.raises(ValueError, match="no compatible drift"):
        ruler.fit(mesh, gain, opening, m)
