"""Receivers, tampering, eligibility, clocks and actual forward predictions."""

from hashlib import sha256
import json

import numpy as np
import pytest

from . import candidate, continuum, observer, reader, versions


@pytest.mark.parametrize("level", [0, 1, 2, 3, "repeat"])
def test_delivery_and_no_extra_reads(level):
    log, tape = reader.read(level)
    T = log["passes"]
    with np.load(reader.ROOT / str(level) / "versions.npz") as f:
        saved = dict(f)
    snapshots = versions.audit(log, tape, saved)
    assert len(snapshots) == T + 1
    assert all(len(a) == T for a in tape.values())
    assert log["stop_flags"][:-1] == [3] * T and log["stop_flags"][-1] != 3
    assert saved["hand"].shape == (int(saved["seal"].max()), len(log["faces"]))
    previous = np.zeros(len(log["faces"]), int)
    # Independent branch calculation from the actual recorded gaps.
    for t, hand in enumerate(saved["hand"], 1):
        i = np.flatnonzero(hand)
        dt = t - previous[i]
        mean = np.cos(dt * np.pi / 6 + (i % 2) * np.pi / 2)
        assert np.all(1 + hand[i] * mean > 1e-10)
        previous[i] = t
    assert np.array_equal(previous, saved["seal"])
    rec, data, hands, left = observer.receive(level, 0)
    assert "seed" not in rec
    assert left["active_sha256"] == sha256(snapshots[-1].tobytes()).hexdigest()
    assert left["last_repair"] == T and left["last_receipt"] + 1 == left["seal"]
    assert np.array_equal(hands, saved["hand"][:T])
    for key in data:
        np.testing.assert_array_equal(data[key], tape[key])
    prior = json.loads((reader.ROOT.parent / "versions.json").read_text())
    row = next(r for r in prior if r["address"] == level)
    assert left == row["receipts"][0]
    assert left["active_sha256"] == row["receipts"][1]["active_sha256"]
    if level != "repeat":
        hashes = json.loads((reader.ROOT.parent / "passive.json").read_text())[
            str(level)
        ]["sha256"]
        for key, stamp in hashes.items():
            assert (
                sha256((reader.ROOT / str(level) / key).read_bytes()).hexdigest()
                == stamp
            )


def test_replay_and_empty_stop():
    log, data, book = candidate.simulate(0)
    original, raw = reader.read(0)
    assert log == original
    for k in data:
        assert data[k].tobytes() == raw[k].tobytes()
    versions.audit(log, data, book)
    for seed in range(200):
        quiet, empty, cert = candidate.simulate(0, seed)
        if not quiet["passes"]:
            break
    assert not quiet["passes"]
    versions.audit(quiet, empty, cert)
    full = list(observer.packets(quiet, empty, cert))
    assert observer.unpack(full)[2].shape == (0, 20)
    assert not reader.verify(quiet, empty)[0].size


def test_tamper_sign_copy_timing_and_seal():
    log, data, book = candidate.simulate(0)
    packets = list(observer.packets(log, data, book))
    with pytest.raises(ValueError):
        observer.unpack(packets[:-1])
    packets[3]["rate"][0, 0] += 0.001
    with pytest.raises(ValueError, match="conflicting"):
        observer.unpack(packets)
    j, odd, _ = reader.verify(log, data)
    i, e = np.argwhere(odd)[0]
    data["lo"][i, e], data["hi"][i, e] = data["hi"][i, e], data["lo"][i, e]
    with pytest.raises(ValueError, match="split"):
        reader.verify(log, data)
    log, data, book = candidate.simulate(0)
    remote = 6
    book["hand"][log["passes"] - 1, remote] *= -1
    with pytest.raises(ValueError, match="active_root"):
        versions.audit(log, data, book)
    routes = log["flood"]["observer_0_arrivals"]
    with pytest.raises(ValueError, match="seal"):
        versions.check_seal(
            routes,
            log["passes"],
            0,
            book["active_root"][0],
            "00" * 32,
            book["hand"][book["seal"][0] - 1, 0],
            book["local_root"][0],
        )


def test_hand_and_modular_step():
    # Heisenberg action in the chosen sign convention on a complete matrix basis.
    rho = np.array([0.75, 0.25])
    U = np.diag([1, np.exp(-1j * versions.THETA)])
    sigma = np.diag(rho ** (-1j * versions.DU))
    for a in np.eye(4).reshape(4, 2, 2):
        np.testing.assert_allclose(
            U.conj().T @ a @ U, sigma @ a @ sigma.conj().T, atol=1e-14
        )
    hand = observer.receive(3)[2]
    result = observer.phase(hand)
    assert abs(result["phase"] - versions.THETA) < 3 * result["phase_se"]
    assert result["held_fitted"] < min(
        result[k] for k in ("held_three", "held_reversed", "held_parked")
    )


def test_previous_version_paths():
    # Explicitly propagate the latest origin version in a receiver's journal.
    log, _ = reader.read(1)
    links = np.array(log["neighbors"])
    n = len(links)
    known = np.full((n, n), -1)
    np.fill_diagonal(known, 0)
    for v in range(1, log["passes"] + 1):
        known = np.maximum(known, known[links].max(axis=1))
        np.fill_diagonal(known, v)
        for j, d, _ in log["flood"]["observer_0_arrivals"]:
            assert known[0, j] == max(-1, v - d)


def test_first_forecast_uses_only_past():
    rng = np.random.default_rng(7)
    X, Z, P = rng.normal(size=(3, 49, 2))
    k = np.array([0.25, 0.65])

    # At a 9-count latency, only versions through 32 can be used at 41.
    # Target is version 49. Anything in between can change arbitrarily.
    def apply():
        return continuum.forward(X, Z, P, k, np.sqrt(k), 0.33, 17, start=32)

    first = apply()
    assert first["windows"] == 1
    for a in (X, Z, P):
        a[32:48] = np.nan
    assert apply() == first


def test_held_repeat_forecast():
    result = continuum.fit("repeat")
    row = result["forward"][3]
    assert result["receipt"]["last_repair"] == 98
    assert row["lag"] == 8 and row["windows"] == 42
    assert row["continuum"] < min(row["zero"], row["constant"], row["reversed_rate"])
    assert result["worst_error_bins"] < 0.5
    assert result["live"]["first_issued"] == 79 and result["live"]["lag"] == 55
    assert result["live"]["last_target"] == 98
    assert result["live"]["continuum"] < result["live"]["zero"]


@pytest.mark.parametrize("address", [3, "repeat", "prospective"])
def test_actual_issued_predictions(address):
    from . import issued

    result = issued.score(address)
    bench = next(
        row
        for row in json.loads((reader.ROOT.parent / "continuum.json").read_text())
        if row["level"] == address
    )["live"]
    assert bench["windows"] == result["answered"] and result["unanswered"] == 8
    assert result["field_mse"] == pytest.approx(bench["continuum"])
    assert result["raw_mse"] == pytest.approx(bench["raw_local_mse"])
    assert result["field_mse"] < min(
        bench["zero"], bench["constant"], bench["reversed_rate"]
    )
    assert result["receipt"]["seal"] > bench["last_target"]


def test_first_received_front_has_no_future():
    class Capture:
        def open(self, opening, delay):
            self.delay = delay
            self.first = []
            assert "seed" not in opening

        def step(self, v, root, flag, codes, lo, hi, rate, close):
            self.first.append((v, codes, close))
            close[:] = np.nan  # readout cannot affect the journal

    c = Capture()
    log, data, _ = candidate.simulate(0, receiver=c)
    assert c.delay == 5
    t, codes, close = c.first[0]
    assert t == 6 and np.isnan(close).all() and np.isfinite(data["close"]).all()
    from ..chime import sphere

    np.testing.assert_array_equal(codes, sphere._codes(log)[:, :3])
