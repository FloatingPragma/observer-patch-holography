"""Regression and negative tests for records, rates, clocks and the aggregate bound."""

import json
from pathlib import Path

import numpy as np
import pytest

from ..chime import ports
from ..unison import observer
from ..unison.ports import active
from . import comparison, expansion, joint, panel, receive, sky


def stored(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_text())


def test_blind_endpoint_solution():
    for amplitude in (0.42, 1.0, 1.71, 3.5):
        du = 0.052
        u = np.arange(38) * du - 0.78
        g = du * amplitude / np.diff(np.arcsinh(np.tan(u)))
        L, v, r, pred, _ = expansion.project(g, du)
        assert L == pytest.approx(amplitude)
        np.testing.assert_allclose(r, amplitude * np.cos(u[:-1] + du / 2), atol=1e-12)
        np.testing.assert_allclose(pred, g, atol=1e-12)
        g[8] *= 0.98
        fit = expansion.test(g, np.full(len(g), 1e-8), du)
        assert fit["below"] == fit["incompatible"] == 1
        np.testing.assert_allclose(fit["coefficients"], v, atol=1e-12)
    with pytest.raises(ValueError):
        expansion.project(np.ones(37), 0.11)


def test_angular_calibration_and_power_controls():
    r = stored(comparison)
    for name in ("quiet", "rise", "detuned", "positive", "negative", "turn", "frozen"):
        fresh = comparison.evaluate(name)
        assert fresh["receipts"] == r[name]["receipts"]
        np.testing.assert_allclose(fresh["g_wave"], r[name]["g_wave"], atol=1e-10)
        assert fresh["cosine"]["incompatible"] == r[name]["cosine"]["incompatible"]
        assert fresh["three_bin"]["E"] == pytest.approx(
            r[name]["three_bin"]["E"], abs=1e-7
        )
    assert (
        r["quiet"]["cosine"]["incompatible"] == r["turn"]["cosine"]["incompatible"] == 0
    )
    assert r["rise"]["cosine"]["above"] == r["negative"]["cosine"]["above"] == 35
    assert r["positive"]["cosine"]["below"] == 35
    assert r["rise"]["cosine_pin"]["above"] >= 23
    assert r["rise"]["three_bin"]["E"] == pytest.approx(-9 / 16384, abs=1e-5)
    assert r["frozen"]["three_bin"]["K"] == pytest.approx(1 / 3, abs=1e-4)
    assert r["detuned"]["spin"]["bias"]["chi2"] > 10000
    assert r["detuned"]["spin"]["bias_corrected"]["chi2"] < 80


def test_joint_quiet_and_modular_clock():
    r = joint.run()
    assert r["receipts"] == stored(joint)["receipts"]
    assert r["probe"]["reports"] == 71262 and r["probe"]["max_bin_error_upper"] < 0.5
    assert r["changed_by_fine_replay"] == [0, 0, 0]
    assert r["cutoff"]["report_bits"] == r["scalar_bits"] == 70
    assert r["by_degree"][1]["joint_finite"] < 0.00311
    assert r["by_degree"][2]["joint_finite"] < 0.02912
    assert r["by_degree"][2]["frozen"]["log_ratio"] > 50
    assert r["by_degree"][4]["joint_finite"] > 0.2
    clock = sky.evaluate("quiet")["interval"]
    assert abs(clock["elapsed"] - clock["free"]["elapsed"]) < 0.001
    assert clock["long"]["modular"]["nats_over_static_bound"] > 240
    assert max(clock["modular_ticks"]) > 2 * min(clock["modular_ticks"])


def test_bulk_continuation_confound():
    prefix = sky.evaluate("horizon")["sky"]["nominal"]
    assert prefix["wave"]["relative_error"] < 2e-5
    assert prefix["wave"]["max_held_norm_error"] > 1e-5
    assert prefix["static"]["relative_error"] > 0.3
    assert prefix["max_descendant_error"] < 0.01
    assert prefix["double_slope_input"]["inverse_change"] < 1e-12
    assert prefix["double_slope_input"]["max_descendant_error"] > 50


def test_extra_column_must_be_committed_and_consistent():
    root = receive.ROOT
    log = json.loads((root / "panel" / "home.json").read_text())
    with np.load(root / "quiet" / "field.npz", allow_pickle=False) as f:
        field = dict(f)
    with np.load(root / "panel" / "lab.npz", allow_pickle=False) as f:
        book = dict(f)
    lab = book.pop("lab")
    lab[0, 0, 14] ^= 1
    with pytest.raises(ValueError, match="chain"):
        observer.delivered(log, dict(field, lab=lab), book, 0, corner_bundle=True)
    isolated = lab[:, :, :14].copy()
    isolated[0, 0, 5] += 1
    with pytest.raises(ValueError, match="corner"):
        receive.laboratory(log, isolated)


def test_12_observed_columns_and_muting():
    gram = ports.H.reshape(12, 25)
    probs = panel.probabilities()
    response = active.extract(probs[:576].reshape(12, 12, 4))
    np.testing.assert_allclose(response, (gram @ gram.conj().T).real, atol=1e-12)
    np.testing.assert_allclose(probs[576:], 0.5, atol=1e-12)
    for name in ("panel", "reach"):
        result = panel.audit(name)
        assert result["receipts"] == stored(panel)[name]["receipts"]
        d = result["selected"]
        assert d["lower95"] > 0.15
        assert d["muted"]["singular"][-1] < 0.02
    with pytest.raises(ValueError):
        panel.read(np.zeros((37, 1280), dtype=int))
