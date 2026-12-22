"""Checks of locally decoded ordinals, reciprocal charts, carried registers and material phases."""

from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations
import json
import math
from pathlib import Path

import numpy as np
import pytest

from ..radar_frames import rail
from . import custody, trains


@pytest.fixture(scope="module")
def data():
    return json.loads(Path(__file__).with_name("results.json").read_bytes())


def test_receivers_read_only_the_two_actual_signal_words():
    ref, orth = np.eye(6)[:2]
    swap = np.eye(36).reshape(6, 6, 6, 6).swapaxes(0, 1).reshape(36, 36)
    minus = (np.eye(36) - swap) / 2
    for word, p in ((np.kron(ref, ref), 0), (np.kron(ref, orth), 0.5)):
        assert np.vdot(word, minus @ word) == p
    rng = np.random.default_rng(71233)
    values = rng.integers(0, 512, 4000)
    decoded, valid, lost = trains.transmitted(values, np.ones(len(values), bool), rng)
    np.testing.assert_array_equal(decoded[valid], values[valid])
    assert valid.sum() + lost == len(values)
    assert not trains.transmitted(values, valid, rng, cut=True)[1].any()
    for offset0, offset1 in ((19, 451), (203, 11)):
        origin = np.array([offset0, offset1])
        assert trains.elapsed(origin, origin + [4, 16]) == 8
        assert trains.elapsed(origin, origin - [4, 16]) == -8
        assert trains.elapsed(origin, origin + [4, 16], "arithmetic") == 10
        with pytest.raises(ValueError, match="incomparable"):
            trains.elapsed(origin, origin + [1, -1])


def test_scalar_interval_and_arbitrary_collinear_subdivision():
    for duration in range(1, 23):
        for distance in range(-duration + 1, duration):
            u, v = duration - distance, duration + distance
            length = trains.elapsed((0, 0), (u, v))
            assert math.isclose(length**2, duration**2 - distance**2, rel_tol=2e-15)
            assert math.isclose(length / u * length / v, 1.0, rel_tol=2e-15)
            assert math.isclose(trains.elapsed((0, 0), (7 * u, 7 * v)), 7 * length)
    # Changing direction separates a sum of actual legs from endpoint-only timing.
    assert trains.elapsed((0, 0), (4, 16)) + trains.elapsed((4, 16), (20, 20)) == 16
    assert trains.elapsed((0, 0), (20, 20)) == 20


def test_all_pulse_banks_and_signed_local_examples(data):
    for lab, summary in zip(data["labs"], data["summary"], strict=True):
        for probe, train in zip(lab["emitter_readings"], lab["train_records"], strict=True):
            assert len(probe["cadence"]) == train["recorded_emissions"] == 167
            assert train["directed_hop_banks"] == 167 * (len(data["native_route"]) - 1)
            for tick in probe["cadence"]:
                assert tick["positive_completed_turn"]
                assert all(sum(row) == custody.SHOTS for row in tick["XY"])
            assert train["erased_packet_hops"] > 0
        assert lab["blocked_train_accepted"] == 0
        held = lab["raw_radar"]["held"]
        assert min(p["all_requested_charts"] for p in held) == summary["minimum_shared_event_returns"]
        assert len(lab["raw_radar"]["calibration"]) == 10
        for panel in [*held, *lab["raw_radar"]["calibration"].values()]:
            t, x = panel["event"]
            for f, frame in panel["pairs"].items():
                counts = np.asarray(frame["event_key_by_reply_or_erasure"])
                assert counts.sum() == trains.N and counts[0, 1] == counts[1, 0] == 0
                beta = Fraction(*rail.SPEEDS[f])
                for record, command in zip(
                    frame["signed_clock_receipts"],
                    ((t - x) / (1 - beta), (t + x) / (1 + beta)),
                    strict=True,
                ):
                    for ex in record["local_word_examples"]:
                        assert (
                            list(np.subtract(ex["at_stop"], ex["baseline"])) == record["serial_differences"]
                        )
                    du, dv = record["serial_differences"]
                    assert (du, dv) == (command * (1 - beta), command * (1 + beta))
                    assert record["accepted"] == counts[0, 0] + counts[1, 1]
        for f, g in combinations(rail.SPEEDS, 2):
            receipt = summary["radar"]["geometric"]["charts"][f + "→" + g]
            assert receipt["held_pairs"] == 5 and receipt["held_prediction_error"] < 1e-10
            assert receipt["timelike_held_Q_ratio"] == receipt["product"] == 1
            vf, vg = Fraction(*rail.SPEEDS[f]), Fraction(*rail.SPEEDS[g])
            square = (1 + vg) * (1 - vf) / ((1 - vg) * (1 + vf))
            np.testing.assert_allclose(receipt["factors"], [math.sqrt(square), 1 / math.sqrt(square)])
        assert summary["radar"]["arithmetic"]["charts"]["home→east"]["product"] == 25 / 16
        for f in ("east", "west"):
            assert summary["radar"]["geometric"]["rods"][f]["stationary_length_ratio"] == 0.8


def test_swap_carriage_and_sector_readback_on_both_materials():
    swap = np.eye(36).reshape(6, 6, 6, 6).swapaxes(0, 1).reshape(36, 36)
    # The calibrated whole-holder SWAP transports both an unknown superposition and a sharp label.
    for sector in (0, 1):
        blank = np.eye(6)[0]
        label = np.eye(6)[3 * sector]
        hand = (np.eye(6)[3 * sector] + 1j * np.eye(6)[3 * sector + 1]) / math.sqrt(2)
        for payload in (label, hand):
            np.testing.assert_allclose(swap @ np.kron(payload, blank), np.kron(blank, payload), atol=1e-15)
        for pos in (-6, -4, 0, 4, 6):
            m = custody.operation(pos, 0.75, sector)
            np.testing.assert_allclose(m.conj().T @ m, np.eye(2), atol=1e-13)
            assert np.max(abs(m - np.diag(m.diagonal()))) < 1e-13
    np.testing.assert_array_equal(custody.label_probabilities(0.75), [0, 1])
    generator = np.random.default_rng(210992)
    for _ in range(240):
        legs = generator.integers(0, 510, (2, 2)).tolist()
        with localcontext() as ctx:
            ctx.prec = 48
            exact = int(sum(Decimal(a * b).sqrt() for a, b in legs))
        assert custody.whole_ticks(legs) == exact
    with pytest.raises(ValueError, match="one or two"):
        custody.whole_ticks([[2, 2]] * 3)


def test_fixed_home_public_records_and_held_material_controls(data):
    admitted = 0
    for lab in data["labs"]:
        for f, rec in lab["reunions"].items():
            log = rec["local_latch"]
            assert log["identical_complete_records"] == log["both_read"]
            admitted += log["both_read"]
            assert rec["changed_latch"]["identical_complete_records"] == 0
            assert rec["lost_exchange"]["refused_at_epoch"] == rec["traveller"]["exchange_path"][0][0]
            assert rec["home"]["final_port"] == rec["traveller"]["final_port"] == data["native_route"][32]
            assert rec["forecast_whole_ticks"] == log["traveller_whole_ticks"]
            for clock in rec["two_material_phase_checks"]:
                assert clock["difference"] <= clock["bound_99"]
            dt, dx = (
                rec["independent_home_radar"]["radar_elapsed"],
                rec["independent_home_radar"]["signed_radar_distance"],
            )
            expected = Fraction(dx, dt)
            assert expected == Fraction(*rail.SPEEDS[f])
            end = rec["traveller"]["stops"][-1]
            assert abs(end["elapsed"] / log["home_whole_ticks"] - math.sqrt(1 - expected**2)) < 1e-12
            for example in log["examples"]:
                home, travel = example[:9], example[9:18]
                assert home[3] == travel[3] == 2
                assert home[4] == log["home_whole_ticks"] and travel[4] == log["traveller_whole_ticks"]
                assert home[5:] == log["home_history"] and travel[5:] == log["travel_history"]
        act = lab["phase_response"]
        assert all(v[0] == 0 and v[1] < 0.01 for v in act["pulse"]["mismatch_99"].values())
        assert all(v[0] > 0.85 for v in act["ordinary"]["mismatch_99"].values())
        for tag in lab["native_unrouted_source"]:
            assert tag["rest_and_boosted_sector_counts"] == [[custody.SHOTS, 0], [0, custody.SHOTS]]
    assert admitted == 1523
