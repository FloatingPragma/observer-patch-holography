import json
from pathlib import Path
import numpy as np
from . import chords, gain, receive


def test_ideal_and_holdout_closure():
    axes = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / np.sqrt(3)
    lines = [{"power": 1} for _ in range(5)]
    row = chords.compare(dict(rate=lines, close=lines), axes, [-0.93, 0.76, -0.18])
    assert row["max_recurrence_residual"] < 1e-12
    assert row["max_imag"] < 1e-12
    assert row["constant_gain"]["relative_error"] > 0.15
    D = np.array(row["inverse_real"])
    t = np.asarray(row["optical"])
    g = 0.15 * np.cos(t) + 1.3 * np.sin(t)
    R = D / np.outer(g, g)
    r = chords.audit(R)
    assert abs(r["curvature"] - (0.15**2 + 1.3**2)) < 1e-12
    assert max(abs(np.array(r["cross_defect"]))) < 1e-12
    assert r["relative_error"] < 1e-12
    R[6, 0] += 1
    R[0, 6] += 1
    assert abs(chords.audit(R)["cross_defect"][0]) > 0.001


def test_readings_preserve_defects():
    stored = json.loads(Path(gain.__file__).with_suffix(".json").read_text())
    log, tape, h = receive.load("series")
    row = gain.analyze(log, tape, h, receive.load("series", 15)[2])
    np.testing.assert_allclose(
        row["measured"]["4"]["gain"], stored["4804"]["measured"]["4"]["gain"]
    )
    raw = chords.run()
    np.testing.assert_allclose(
        raw["forward"]["inverse_real"], row["forward"]["inverse_real"]
    )
    repeats = json.loads(Path(gain.__file__).with_name("repeat.json").read_text())
    for trial in repeats["attempts"]:
        if "analysis" in trial:
            replay = stored[str(trial["seed"])]
            for name in ("home", "relay"):
                assert replay[name] == trial["receipts"][name]
    for r in stored.values():
        assert r["forward"]["max_recurrence_residual"] > 0.01
        assert r["forward"]["max_imag"] > 0.001
        value = r["measured"]["4"]
        assert value["no_slope"]["curvature"] is None
        assert 0.02 < value["forward"]["relative_error"] < 0.03
        assert 0.025 < value["forward"]["cross_defect"][0] < 0.03
        assert value["forward"]["max_held_norm_error"] > 0.04
        assert value["rms"] < 0.05
        assert r["measured"]["3"]["forward"]["relative_error"] > 0.07


def test_no_spurious_analytic_continuation():
    r = chords.run()
    first = r["forward"]
    assert min(v["minimum_radius"] for v in first["poles_inside"]) < 0.94
    assert max(abs(np.asarray(first["diagonal_before_zero"]))) > 0.004
    corrected = r["positive"]
    assert max(abs(np.asarray(corrected["diagonal_before_zero"]))) < 1e-12
    assert 0.008 < corrected["max_descendant_error"] < 0.009
    assert corrected["modular_gain"]["relative_error"] < 1e-12
    saved = json.loads(Path(gain.__file__).with_suffix(".json").read_text())
    for row in saved.values():
        new = row["measured"]["4"]["positive"]
        assert 0.02 < new["relative_error"] < 0.025
        assert new["max_held_norm_error"] > 0.045
