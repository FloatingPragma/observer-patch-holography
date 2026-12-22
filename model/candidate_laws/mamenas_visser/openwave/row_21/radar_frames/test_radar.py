"""Independent projector, geometry, receipt, material-rate and moving-rod checks."""

from collections import deque
from copy import deepcopy
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
import pytest

from model.executable_model import federation
from model.candidate_laws.mamenas_visser import candidate as law
from . import clocks, rail
from .__main__ import CAL, MAIN, MOVING_ROD, PAIRS, SLOW, events


@pytest.fixture(scope="module")
def data():
    return json.loads(Path(__file__).with_name("results.json").read_text())


def test_native_swap_words_and_relay_front(data):
    swap = np.eye(36).reshape(6, 6, 6, 6).swapaxes(0, 1).reshape(36, 36)
    antisymmetric = (np.eye(36) - swap) / 2
    ref, orth = np.eye(6)[:2]
    for word, expected in ((np.kron(ref, ref), 0), (np.kron(orth, ref), 0.5)):
        assert word @ antisymmetric @ word == expected
    assert 1 / 4096 == 0.5**rail.BANK
    np.testing.assert_array_equal(
        rail.decode_rails(np.array([0, 1, 0, 1]), np.array([0, 0, 1, 1])), [-1, 0, 1, -1]
    )
    path = data["port_geodesic"]
    board = federation(2)
    distance = {path[0]: 0}
    queue = deque([path[0]])
    while queue:
        at = queue.popleft()
        for near in board.neighbours[at]:
            if near not in distance:
                distance[near] = 1 + distance[at]
                queue.append(near)
    assert distance[path[-1]] == max(distance.values()) == len(path) - 1 == 64
    assert [distance[p] for p in path] == list(range(len(path)))
    # The actual calendar allows a local hold or one neighbour at the next depth.
    for start in (0, 19, 32, 64):
        reached = {start}
        for time in range(65):
            assert reached == {i for i in range(65) if abs(i - start) <= time}
            reached = {i + delta for i in reached for delta in (-1, 0, 1) if 0 <= i + delta <= 64}


def proper_null(frame, event, r=1):
    xdot = Fraction(*rail.SPEEDS[frame])
    t, x = event
    return r * (t - x) / (1 - xdot), r * (t + x) / (1 + xdot)


def test_front_encounters_and_independent_rod_identity():
    for event, receivers in events().items():
        for frame in receivers:
            observed = rail.meetings(frame, event)
            assert observed == proper_null(frame, event)
            u, v, out, back = rail.light_route(frame, event)
            assert sum(abs(b - a) for a, b in zip(out, out[1:])) == event[0] - min(u, v)
            assert sum(abs(b - a) for a, b in zip(back, back[1:])) == max(u, v) - event[0]
            assert out[-1] == back[0] == event[1]
    lengths = {}
    for receiver, endpoints in MOVING_ROD.items():
        for (time, position), offset in zip(endpoints, (-20, 20), strict=True):
            assert position == rail.position("slow_east", time) + offset
        left, right = [proper_null(receiver, end) for end in endpoints]
        assert sum(left) == sum(right)
        lengths[receiver] = (right[1] - right[0] - left[1] + left[0]) / 2
    speed = proper_null("slow_west", (12, 4))
    relative = (speed[1] - speed[0]) / sum(speed)
    assert relative == Fraction(3, 5)
    assert lengths["slow_west"] / lengths["slow_east"] == Fraction(4, 5)
    for a, b in PAIRS:
        x, y = proper_null(a, CAL), proper_null(b, CAL)
        factors = [j / i for i, j in zip(x, y, strict=True)]
        assert (factors[0] * factors[1] == 1) == (a != "home")
        for ev in MAIN:
            ua = proper_null(a, ev)
            assert tuple(f * z for f, z in zip(factors, ua, strict=True)) == proper_null(b, ev)


def test_raw_tags_clock_appointments_and_flipped_direction(data):
    budget = 0
    for lab in data["labs"]:
        assert lab["cut_link"]["all_chart_keys"] == 0
        common = {tuple(e["event_time_position"]): e for e in lab["held_coincidences"]}
        for entry in common.values():
            assert entry["all_chart_keys"] > 0.94 * rail.STARTS
            for panel in entry["panels"].values():
                table = np.asarray(panel["true_key_by_response_including_erasure"])
                assert table.sum() == rail.STARTS and table[0, 1] == table[1, 0] == 0
                for leg in (panel["out"], panel["back"]):
                    for step in leg:
                        a, b = step["from_to"]
                        assert abs(b - a) == 1
                        if "cross_minus_counts_on_bright_rail" in step:
                            bank = step["cross_minus_counts_on_bright_rail"]
                            counts = np.asarray(step["erasures_and_receipts_by_bit"])
                            assert bank[0] == counts[:, 0].sum() and sum(bank) == counts.sum()
        for frame, ends in MOVING_ROD.items():
            for ev, offset in zip(ends, (-20, 20), strict=True):
                token = lab["rod_end_tokens"][str(offset)]
                start = token["bounds"][0]
                assert token["positions"][ev[0] - start] == ev[1]
                table = np.asarray(common[ev]["panels"][frame]["true_key_by_response_including_erasure"])
                np.testing.assert_array_equal(table.sum(axis=1), token["enrolled_tokens_by_bit"])
        for mode, banks in lab["modes"].items():
            all_clocks = list(banks["clocks"].items()) + [
                (f, trace)
                for pair in banks["calibration_pairs"].values()
                for f, trace in pair["clocks"].items()
            ]
            for f, trace in all_clocks:
                for tick, row in enumerate(trace["increments"], start=trace["bounds"][0] + 1):
                    assert row["site"] == data["port_geodesic"][32 + rail.position(f, tick)]
                    assert row["clock_edge"][0] == row["site"] % 12
                    assert row["active"] == (
                        mode == "ordinary" or f not in ("east", "west") or tick % 5 != 0
                    )
                    assert all(
                        sum(draws) == clocks.SHOTS and draws[2] == 0 for draws in row["counts"].values()
                    )
                    budget += 2
        hand = clocks.stamps(lab["modes"]["ordinary"]["clocks"]["home"])
        panel = common[(4, 4)]["panels"]["home"]
        null = clocks.read_event(hand, panel)
        assert null[0] == (0, 0) and null[1][0] > 0
        swapped = deepcopy(panel)
        swapped["out"][0]["from_to"].reverse()
        with pytest.raises(ValueError, match="disconnected"):
            clocks.read_event(hand, swapped)
        late = deepcopy(panel)
        late["ordered_emission_bounce_receipt"][1] += 1
        with pytest.raises(ValueError, match="span"):
            clocks.read_event(hand, late)
        corrupted = deepcopy(panel)
        corrupted["true_key_by_response_including_erasure"][0][1] = 1
        with pytest.raises(ValueError, match="identify"):
            clocks.read_event(hand, corrupted)
    assert budget == 2744 and budget <= clocks.COMPARISONS


def test_material_angle_from_native_generator_spectrum(data):
    for lab in data["labs"]:
        s = np.sqrt(lab["contrast_stocks"]["phi_estimate"])
        vectors = law.port_vectors()[0]
        expected = []
        for edge in law.LABELLING:
            v, w = vectors[list(edge)]
            phase = np.pi / 5 * np.linalg.norm(s * (v + w) / 4 + s**2 * np.cross(v, w) / 8)
            expected.append(phase)
            quadratures = clocks.meter(edge, s, True)
            angle = np.arctan2(*(quadratures[q][0] - quadratures[q][1] for q in ("Y", "X")))
            assert abs(angle - phase) < 1e-12
            gate = clocks.meter(edge, s, False)
            np.testing.assert_allclose([gate["X"][0], gate["Y"][0]], [1, 0.5], atol=1e-12)
        assert max(expected) - min(expected) < 1e-12


def test_each_held_claim_and_matching_controls(data):
    for lab in data["summary"]:
        usual = lab["clock_comparisons"]["ordinary"]
        gated = lab["clock_comparisons"]["four_in_five"]
        for observer in ("east", "west"):
            assert clocks.intersects(
                usual["stationary_rod"][observer]["traveller_hand_over_home_radar_duration_99"], (1, 1)
            )
            assert clocks.intersects(
                gated["stationary_rod"][observer]["traveller_hand_over_home_radar_duration_99"], (0.8, 0.8)
            )
            assert clocks.intersects(usual["stationary_rod"][observer]["moving_divided_by_rest_99"], (1, 1))
            assert not clocks.intersects(
                usual["stationary_rod"][observer]["moving_divided_by_rest_99"], (0.8, 0.8)
            )
            assert clocks.intersects(
                gated["stationary_rod"][observer]["moving_divided_by_rest_99"], (0.8, 0.8)
            )
            for mode, target in ((usual, 25 / 16), (gated, 1)):
                fit = mode["pairs"]["home_to_" + observer]
                assert clocks.intersects(fit["held_interval_ratio_99"], (target, target))
                assert fit["held_agree"] == fit["held_coordinate_pairs"] == 5
        for pair in ("east_to_west", "_to_".join(SLOW)):
            assert clocks.intersects(usual["pairs"][pair]["held_interval_ratio_99"], (1, 1))
        assert clocks.intersects(usual["moving_rod"]["opposite_divided_by_comoving_99"], (0.8, 0.8))
        assert clocks.intersects(usual["moving_rod"]["relative_speed_in_front_units_99"], (0.6, 0.6))
        assert clocks.intersects(
            usual["moving_rod"]["comoving_hand_over_opposite_radar_duration_99"], (0.8, 0.8)
        )
