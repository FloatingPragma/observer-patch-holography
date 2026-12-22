"""Tests on the complete saved observations and small independent replays."""

import json
import numpy as np
import pytest

from . import (
    clock,
    comparisons,
    conditioning,
    delivery,
    memory,
    observations,
    ports,
    reduced,
    replay,
    sharp,
    sky,
    sphere,
)


@pytest.mark.parametrize("level", range(4))
def test_origin_and_replay(level):
    path = replay.ROOT / str(level)
    log = replay.get(path / "home.json")
    sphere.verify(log)
    assert log == sphere.settle(level, log["seed"])
    assert log["stop_flags"][-1] != 3
    assert log["control"]["unresolved_pairs"] > 0
    tape = dict(np.load(path / "monitor.npz"))
    fresh = memory.monitor(log, 200 + level)
    for key in tape:
        np.testing.assert_allclose(fresh[key], tape[key], atol=1e-10)
    received, field, info = delivery.audit(log, tape)
    assert info["origins"] == 20 * 4**level
    basis = conditioning.modes(received)
    n = len(basis[0])
    assert n == 10 * 4**level + 1
    primary = observations.primary(received, field, basis)
    predicted = replay.get(replay.ROOT.parent / "results.json")["levels"][level]
    np.testing.assert_allclose(
        primary["calculation"]["relative_covariance_bound"],
        predicted["primary"]["calculation"]["relative_covariance_bound"],
        atol=1e-10,
    )
    assert primary["calculation"]["width_error"] < 1e-10
    assert (
        primary["terminal_scores"]["learned"]["late_rms_z"]
        < primary["terminal_scores"]["omit_history"]["late_rms_z"]
    )
    reduced.audit(log, tape, basis)
    assert sky.measure(log) == replay.get(path / "sky.json")
    sky_data = sky.decode(replay.get(path / "sky.json"))
    assert sky_data["cross_echo_test"]["largest_excess"] > 0
    assert sky_data["cross_echo_test"]["all_waits_resolved"]
    assert comparisons.tags(log) == replay.get(path / "tags.json")
    signs = clock.decode(replay.get(path / "clock.json"))
    assert signs["clock"]["paired_rmse"] < signs["clock"]["mismatch_rmse_vs_lapse"]
    # Re-run an independent complete follow-up with its own trajectory.
    with np.load(path / "receiver.npz") as shots:
        first = observations.followups(log, int(shots["first_seed"]), 1, basis)[0]
        # Compare norms within each multiplet, allowing eigensolver basis rotations.
        for k in np.unique(basis[0].round(8)):
            band = basis[0].round(8) == k
            np.testing.assert_allclose(
                np.linalg.norm(first[:, band], axis=1),
                np.linalg.norm(shots["reports"][0][:, band], axis=1),
                atol=1e-7,
            )


def test_reject_false_comparison():
    path = replay.ROOT / "0"
    log = replay.get(path / "home.json")
    packets = list(delivery.packets(log, dict(np.load(path / "monitor.npz"))))
    packets[0]["reports"][0, 0, 0] += 0.125
    with pytest.raises(ValueError, match="opposing"):
        delivery.unpack(packets)


def test_sharp_and_muted():
    path = replay.ROOT / "1"
    audit = ports.audit()
    assert audit["algebra"]["inner_rotations"] == 60
    assert replay.decode_ports(audit)["least"] > 0.39
    assert comparisons.phase()["occupied_residual"] < 1e-12
    log = replay.get(path / "home.json")
    with np.load(path / "sharp.npz") as raw:
        match = sharp.measure(log, repeats=1)
        np.testing.assert_allclose(raw["reports"][:512], match["reports"], atol=1e-7)
        for key in ("alpha", "beta"):
            c = sharp.decode(raw)[key]
            assert c["measured"] > 3 * c["difference_se"]


def test_known_graph_equalities():
    for level in range(4):
        log = replay.get(replay.ROOT / str(level) / "home.json")
        k, _, B = conditioning.modes(log)
        _, A, _, _ = memory.chart(log)
        # 18A - 2C^t C = T^t T on the complete graph, whitened.
        T = np.zeros((len(log["faces"]), len(A)))
        T[np.arange(len(T))[:, None], log["faces"]] = 1
        T /= np.sqrt(A)
        np.testing.assert_allclose(
            18 * np.eye(len(A)) - 2 * B.T @ B, T.T @ T, atol=1e-12
        )
        assert np.max(k) < 9 + 1e-12


def test_custody():
    data = json.loads((replay.ROOT.parent / "results.json").read_text())
    assert replay.hashes(replay.ROOT) == data["payloads"]


def test_local_counts_and_loss():
    from . import ticks

    d = replay.ROOT / "1"
    log = replay.get(d / "home.json")
    receipts = ticks.Receipts(log)
    tape = memory.monitor(log, 201, receipts=receipts)
    packet = receipts.packet()
    ticks.verify(packet, 20, 2, 80)
    assert np.array_equal(tape["late"], np.load(d / "monitor.npz")["late"])
    packet["home_writes"][1, 3] -= 1
    with pytest.raises(ValueError, match="lost"):
        ticks.verify(packet, 20, 2, 80)


def test_released_control_and_finite_limit():
    d = replay.ROOT / "1"
    log = replay.get(d / "home.json")
    muted = memory.monitor(log, 201, mute_release=True)
    with np.load(d / "monitor.npz") as raw:
        assert np.array_equal(raw["early"], muted["early"])
        assert not np.array_equal(raw["late"], muted["late"])
    assert np.array_equal(muted["late"], np.load(d / "muted.npy"))
    compare = replay.get(replay.ROOT / "reset.json")["common_mode_448"]
    assert compare["ideal_variance"] > compare["finite_pair_upper_bound"]


def test_record_only_full_decode():
    for level in range(4):
        row = replay.decode_level(replay.ROOT / str(level))
        assert (
            row["deliveries"][0]["payload_sha256"]
            == row["deliveries"][1]["payload_sha256"]
        )
        assert row["coincidence"]["beyond_three_se"] >= 8
        assert (
            row["muted_scores"]["no_phase"]["late_rms_z"]
            < row["muted_scores"]["learned"]["late_rms_z"]
        )
        if level in (1, 2):
            f = row["followups"]
            fresh = f["fresh"]["lowest_symmetrized"]
            assert (
                abs(fresh["mean"] - f["exact_finite_circuit"]["lowest_symmetrized"])
                < 3 * fresh["se"]
            )
