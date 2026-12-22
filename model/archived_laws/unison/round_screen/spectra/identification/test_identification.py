from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from model.candidate_laws.unison.round_screen import receive
from model.candidate_laws.unison.round_screen.spectra.identification import (
    archive, clock, response,
)


def test_archive_rejects_mismatched_metadata_before_reading(tmp_path):
    payload = b'{"runs":{}}'
    (tmp_path / "manifest.json").write_bytes(payload)
    with pytest.raises(ValueError, match="digest"):
        archive.index(tmp_path, archive.QUIET, "20261218-unforced-v1")
    with pytest.raises(ValueError, match="manifest digest"):
        archive.manifest(tmp_path, dict(manifest="manifest.json", bytes=len(payload),
                                        sha256=sha256(payload + b" ").hexdigest()))


def test_replay_public_active_signs_only():
    log, tape, hands, receipts = receive.both_with_hands(1803)
    assert hands.shape == (log["passes"], len(log["faces"]))
    assert hands.shape[0] < receipts["first"]["seal"]
    delivered = receive.load_with_hands(1803, len(log["faces"]) - 1)
    np.testing.assert_array_equal(hands, delivered[2])
    old_log, old_tape, old_receipts = receive.both(1803)
    assert log == old_log and receipts == old_receipts
    for field in tape:
        np.testing.assert_array_equal(tape[field], old_tape[field])


def linear_fixture():
    # Deliberately unequal coefficients with neither the Arc chart nor its gains.
    rng = np.random.default_rng(16)
    faces = [[0, 1, 2]]
    matrix = np.array([[.25, -.1, 0], [.12, 0, -.2], [0, .35, -.15]])
    gain = -1.7
    pin = .08
    flux = rng.normal(size=(64, 3))
    rate, close, z = np.zeros((3, 64, 3))
    start = np.zeros_like(close)
    opening = np.zeros_like(z)
    for t, driver in enumerate(flux):
        start[t] = close[t-1]
        opening[t] = z[t-1]
        rate[t] = rate[t-1] + (gain * driver - start[t]) @ matrix - pin * opening[t]
        close[t] = start[t] + matrix @ rate[t]
        z[t] = opening[t] + pin * rate[t]
    noise = rng.normal(size=start.shape)
    tape = dict(lo=start+noise, hi=start-noise, close=close,
                rate=np.stack([opening, rate, z, np.zeros_like(z)], axis=-1))
    return faces, tape, flux, matrix, gain, pin


def test_drift_recovers_a_signed_alternative_and_closes_reverse_prediction():
    faces, tape, flux, matrix, gain, pin = linear_fixture()
    fitted = response.fit(faces, tape, flux)
    np.testing.assert_allclose(fitted.slope.toarray(), matrix, atol=1e-14)
    assert fitted.pin == pytest.approx(pin)
    assert fitted.gain == pytest.approx(gain)
    common = response.fit(faces, tape, flux, common=True)
    scores = response.score(fitted, common, faces, tape, flux, 8)["mse"]
    assert scores["given_transfer"] < 1e-22
    assert min(v for k, v in scores.items() if k != "given_transfer") > 1e-5
    with pytest.raises(ValueError, match="addresses"):
        response.score(fitted, common, [[0, 1, 3]], tape, flux, 1)
    with pytest.raises(ValueError, match="unresolved"):
        response.fit(faces, tape, flux * 0)
    tape["rate"][2, 1, 3] = 1
    with pytest.raises(ValueError, match="no-pulse"):
        response.fit(faces, tape, flux)


def test_forecast_does_not_read_intervening_rates_transfers_or_target():
    faces, tape, flux, *_ = linear_fixture()
    model = response.fit(faces, tape, flux)
    def first():
        return next(response.forecasts(model, tape, None, 8))[1][0]
    prediction = first()
    for array in tape.values():
        array[1:9] = np.nan
    flux[:] = np.nan
    np.testing.assert_array_equal(first(), prediction)


def test_endpoints_exclude_crossing_sides_and_other_bank():
    log, tape, hands, _ = receive.both_with_hands(1803)
    faces = log["faces"]
    model = response.fit(faces, tape, receive.loads(log, tape))
    left, right = clock.divide(faces, model)
    left_bank, used = clock.restrict(model, left)
    right_bank, other = clock.restrict(model, right)
    assert not (used & other).any() and not (used | other).all()
    assert left_bank.slope.shape[1] + right_bank.slope.shape[1] == len(left) + len(right)
    pairs = np.array([[5, 11], [5, 12], [13, 15]])
    answer = clock.estimate(model, left, tape, pairs)
    for key in ("lo", "hi"):
        tape[key][:] = np.nan
    tape["close"][:, ~used] = np.nan
    tape["rate"][:, right] = np.nan
    for k in ("rate", "close"):
        tape[k][6:11] = np.nan
    np.testing.assert_array_equal(clock.estimate(model, left, tape, pairs[::-1]), answer[::-1])
    assert len(set(left) & set(right)) == 0


def test_no_hidden_length_in_snapshot_reader():
    # Dense evolution computes an independent answer for shuffled endpoint pairs.
    rng = np.random.default_rng(923)
    matrix = rng.normal(size=(11, 6)) * .2
    model = response.Response(np.empty((0, 2), int), csr_matrix(matrix), .27, 0.)
    combined = np.vstack([matrix, model.pin * np.eye(6)])
    evolution = np.block([[np.eye(6), -combined.T],
                          [combined, np.eye(17) - combined @ combined.T]])
    state = rng.normal(size=(23, 3))
    source = np.array([2, 0, 1, 2, 2, 1])
    gaps = np.array([7, 1, 12, 4, 10, 3])
    target = np.stack([(np.linalg.matrix_power(evolution, n) @ state[:, j])[:6]
                       for n, j in zip(gaps, source, strict=True)])
    guessed = clock.read(model, state[:6], state[6:17], state[17:], target, source)
    np.testing.assert_array_equal(guessed, gaps)


def test_missing_calibration_short_reads_and_conditional_likelihood():
    hands = np.array([[1, 0], [1, -1], [1, 0], [0, 1]])
    assert clock.calibrate(hands)["angle"] is None
    t, u, homes = clock.intervals(hands)
    np.testing.assert_array_equal(u-t, [1, 1, 2])
    assert clock.sign_scores(u-t, homes, hands[u, homes], None) is None
    result = clock.sign_scores(np.array([2, 4, 2]), np.array([0, 0, 2]),
                               np.array([1, -1, 1]), np.pi / 2)
    assert result["log_over_constant"] == pytest.approx(3*np.log(.005) - 2*np.log(.5))


def test_second_order_reader_agrees_with_the_full_step_without_intermediate_data():
    from model.candidate_laws.unison.round_screen.spectra.identification import windows

    faces, tape, flux, *_ = linear_fixture()
    model = response.fit(faces, tape, flux)
    rate = tape["rate"][:4, :, 1].T
    close = tape["close"][:4].T
    pin = tape["rate"][:4, :, 2].T
    templates = list(windows.templates(model, rate, close, pin))
    for label in templates:
        rate, close, pin = model.advance(rate, close, pin)
        np.testing.assert_allclose(label, rate.T, atol=1e-12)
    trial = np.stack(templates, axis=1)
    target = trial[:, [5, 23, 31, 0]]
    answer = windows.classify(trial, target)
    np.testing.assert_array_equal(answer, np.tile([5, 23, 31, 0], (4, 1)))
    np.testing.assert_array_equal(windows.classify(trial, target[:, 1:2]), answer[:, 1:2])


def test_archive_tallies_keep_short_histories_and_shared_endpoints():
    evidence = json.loads(Path(__file__).with_name("readings.json").read_bytes())
    assert evidence["unforced"] == archive.QUIET and evidence["release"] == archive.PULSE
    actual = []
    for level, panel in enumerate(evidence["levels"]):
        training = panel["calibration"]
        actual.append(training["run"])
        for row in panel["tests"]:
            actual.append(row["run"])
            assert row["receivers"] == [0, 20 * 4**level - 1]
            for horizon, result in zip([1, 8, 32], row["scores"], strict=True):
                assert result["horizon"] == horizon
                assert result["intervals"] == (row["writes"] - 1) // horizon
                assert bool(result["mse"]) == bool(result["intervals"])
            c = row["clock"]
            assert c["scored"] + c["adjacent"] + c["longer"] == c["intervals"]
            if not c["scored"]:
                assert not c["banks"] and not c["pairs"]
                continue
            assert c["scored"] == sum(c["by_gap"])
            assert c["both_exact"] <= c["agree"] <= c["scored"]
            for bank in c["banks"]:
                assert bank["exact"] == sum(bank["exact_by_gap"])
                assert bank["exact_pairs"] <= c["pairs"] <= c["scored"]
                assert c["both_exact"] <= bank["exact"] <= c["scored"]
    assert actual == [f"L{level}-{seed}" for level, seed in archive.RUNS]


def test_balanced_clock_experiment_uses_same_splits_and_every_endpoint():
    root = Path(__file__).parent
    windows = json.loads((root / "windows.json").read_bytes())
    primary = json.loads((root / "readings.json").read_bytes())
    for key in ("law", "release", "unforced"):
        assert windows[key] == primary[key]
    for panel, original in zip(windows["levels"], primary["levels"], strict=True):
        assert panel["calibration"] == original["calibration"]
        for trial, source in zip(panel["tests"], original["tests"], strict=True):
            for key in ("run", "active", "manifest", "receivers", "writes"):
                assert trial[key] == source[key]
            starts = trial["starts"]
            assert starts == max(0, source["writes"] - 32)
            settings = [(home, radius) for home in source["receivers"] for radius in (0, 2, 4, None)]
            assert [(b["home"], b["radius"]) for b in trial["banks"]] == (settings if starts else [])
            for bank in trial["banks"]:
                if bank["radius"] == 0:
                    assert bank["corners"] == 3
                assert len(bank["exact"]) == 32
                for exact, near, shifted in zip(bank["exact"], bank["within_one"],
                                                 bank["shifted"], strict=True):
                    assert 0 <= exact <= near <= starts and 0 <= shifted <= starts
