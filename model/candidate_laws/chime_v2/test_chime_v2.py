"""Independent small-sphere regressions and corrupted-record controls for Chime II."""

import json
from pathlib import Path

import numpy as np
import pytest

from ..chime import conditioning, delivery, memory
from . import (
    audit_record,
    candidate,
    certificate,
    channels,
    channels_measure,
    cutoff,
    dispersion,
    finite,
    meters,
    source,
    static,
)


ROOT = Path(__file__).parent
FIRST = ROOT / "records" / "0"


def _npz(path):
    with np.load(path, allow_pickle=False) as arc:
        return dict(arc)


@pytest.fixture
def log():
    return json.loads((FIRST / "home.json").read_text())


def test_seeded_observers_recover_the_same_opening_and_header(log):
    actual = candidate.run(level=0)
    assert actual["log"] == log
    for key, value in _npz(FIRST / "meter.npz").items():
        np.testing.assert_allclose(actual["tape"][key], value, rtol=1e-10, atol=1e-10)
    other, _ = candidate.observe(log, actual["tape"], actual["counts"], observer=19)
    stored = json.loads((FIRST / "header.json").read_text())
    assert actual["header"] == other["header"] == stored["header"]
    assert actual["receipt"]["payload_sha256"] == other["receipt"]["payload_sha256"]
    assert actual["sampler"]["initial_total"] == actual["header"]["J"]
    assert actual["sampler"]["unconditional_alias_log2_upper"] < -250
    assert actual["receipt"]["clock"]["probe_interval"] == 1


def test_source_projection_and_invalid_priority(log):
    result = source.audit(log)
    assert (
        result["odd_contacts"] + result["unused_draws_through_stop"]
        == 30 * log["passes"]
    )
    for row in result["calibrations"]:
        assert row["multiplier"] == pytest.approx(np.log(2) / 2)
        assert row["prior_mean"] > row["cap"]
        assert min(row["vacuum_gap_nats"], row["entangled_gap_nats"]) > 0
    with pytest.raises(ValueError):
        source.audit(dict(log, seed=0))
    ranks = log["ballots"].copy()
    ranks[-1] = ranks[0]
    for failure in ({"ranks": ranks}, {"ready": False}):
        answer = audit_record.announce(log, 7, **failure)
        assert answer["valid"] == 0 and answer["J"] == 7 and answer["received"] == 20


def test_number_conditioning_and_entropic_witness():
    control = audit_record.small_control()
    assert control["max_deviation"] < 1e-11
    assert abs(control["p_ground_given_reading"] - control["independent_guess"]) > 0.01
    witness = certificate.audit()
    assert witness["proportionality_error"] < 1e-11
    assert witness["positive"]["kept_J"] > witness["target"]["kept_J"]
    assert witness["positive"]["erased_J"] < witness["target"]["erased_J"]
    assert np.sum(witness["flag_bin_probabilities"]) == pytest.approx(1)
    with pytest.raises(ArithmeticError, match="thermal sensitivity"):
        audit_record.coefficients(dict(G=np.array([np.eye(2)]), score=np.zeros((1, 2))))


def test_mixed_covariance_and_likelihood(log):
    raw = _npz(FIRST / "meter.npz")
    basis = conditioning.modes(log)
    fit = meters.read(log, raw, basis)
    hot = meters.read(log, raw, basis, prior=1.5 + np.sqrt(2))
    assert audit_record.hot_check(fit, hot)["absolute_discrepancy"] < 1e-9
    k = basis[0]
    cov = fit["cov"][1:]
    np.testing.assert_allclose(cov, meters.analytic(k, 0), atol=1e-11, rtol=0)
    assert np.linalg.det(cov).max() > 0.25 + 1e-4
    # A later observation cannot enter the prediction at release.
    shifted = meters.read(log, dict(raw, late=raw["late"] + 1), basis)
    np.testing.assert_allclose(shifted["means"], fit["means"])
    assert shifted["log_likelihood"] != fit["log_likelihood"]


def test_disagreeing_witness_and_bad_clock(log):
    raw = _npz(FIRST / "meter.npz")
    packets = list(delivery.packets(log, raw))
    packets[0]["reports"][0, 0, 0] += 1
    with pytest.raises(ValueError, match="opposing reports"):
        delivery.unpack(packets)
    counts = _npz(FIRST / "counts.npz")
    counts["late"][0] -= 1
    with pytest.raises(ValueError, match="comparison count"):
        candidate.observe(log, raw, counts)


@pytest.mark.parametrize("level", [0, 3, 202])
def test_integer_resource_bounds(level):
    result = cutoff.audit(level)
    for name in ("raw", "calibrated", "dispersion"):
        budget = result[name]
        scope = budget if name == "dispersion" else result
        gates = scope["max_gates"]
        moment = scope["raw_second_moment_bound"]
        p = budget["negative_log2_error_per_term"]
        # Cancel the common exponential first, even at level 202.
        assert 16 * gates * gates * scope["energy_bound"] <= 1 << (
            budget["oscillator_bits"] - 2 * p
        )
        assert 2 * gates * moment <= 1 << (2 * budget["log2_pointer_radius"] - p)
        assert gates * gates * (1 + gates * moment) <= 1 << (
            budget["negative_log2_pointer_spacing"] - p
        )


def test_dispersion_and_wrong_source(log):
    raw = dispersion.acquire(log)
    result = dispersion.decode(log, raw)
    assert [row["rank"] for row in result["bands"]] == [3, 5]
    for row in result["bands"]:
        assert row["gate_rms_error"] < row["long_wave_rms_error"]
        assert row["muted_rms"] < row["observed_rms"]
    with pytest.raises(ValueError, match="mismatched preparation"):
        dispersion.decode(log, dict(raw, thermal_occupation=0))


def test_two_channels_seeded_batch_and_wrong_forecast(log):
    packet = _npz(channels_measure.DATA / "level_0.npz")
    w, _, B = channels_measure.weight(log)
    sample, end = channels_measure._batch(
        log,
        B,
        w,
        np.random.default_rng(int(packet["seed"])),
        256,
        packet["lags"].tolist(),
    )
    np.testing.assert_allclose(sample, packet["preparation_sample"], atol=1e-10)
    np.testing.assert_allclose(end, packet["terminal"][:, :256], atol=1e-10)
    # Keep only a small panel for this regression, without re-running the large study.
    for key in ("terminal", "forecast"):
        packet[key] = packet[key][:, :1024].copy()
    decoded = channels.decode(log, packet)
    assert [row["lag"] for row in decoded["readings"]] == [1, 2, 3]
    for row in decoded["readings"]:
        g = complex(*row["ordered_prediction"])
        assert complex(*row["alpha_prediction"]) == pytest.approx(4 * g**2)
        assert complex(*row["beta_prediction"]) == pytest.approx(128 * np.pi**2 * g**4)
    packet["forecast"][0, 0, 0] += 1
    with pytest.raises(AssertionError):
        channels.decode(log, packet)


def test_static_relay_and_missing_return():
    result = static.audit(0)
    assert result["false_alarms"] == result["wrong_sign"] == 0
    assert result["weakest_return"] > static.THRESHOLD > result["largest_passive"]
    assert result["exact_defect"] > 0
    raw = _npz(static.ROOT / "0.npz")
    raw["paths"][0, 4, :, :, 1] = raw["paths"][0, 0, :, :, 1].mean(axis=0)
    with pytest.raises(ValueError, match="relay missed"):
        static.decode(raw)


def test_finite_gate_and_retained_overflow(log):
    plan, defect = finite._circuit(log)
    assert len(plan) == 408 and defect < 1e-10
    # Seed reproducibility of the measured source precedes all Kraus choices.
    # Do not require identical hidden Choi eigenvector conventions across BLAS builds.
    fresh = finite._one(plan, np.random.default_rng(finite.SEED))
    with np.load(ROOT / "finite_data" / "primary.npz") as raw:
        assert fresh[0] == raw["J"][0]
        np.testing.assert_array_equal(fresh[1], raw["kick"][0])
        assert np.max(fresh[2]) < len(finite.READOUT)
        assert set(np.unique(fresh[3])) <= {0, 1}
        expected = raw["flags"].sum(axis=1)
    summary = finite.audit()
    assert summary["trials"] == summary["input"]["flagged_trials"] == len(expected)
    assert summary["input"]["flags"]["mean"] == pytest.approx(expected.mean())
    prediction = summary["ideal_prediction"]
    assert prediction["binned_response"] == pytest.approx(memory.H, abs=1e-7)
    actual = summary["finite"]["response"]
    assert actual["mean"] + 4 * actual["se"] < prediction["binned_response"]
