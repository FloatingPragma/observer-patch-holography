"""Rebuild the candidate assessment and test that the evidence checks discriminate."""

from copy import deepcopy
import json
from functools import cache
from math import comb

import numpy as np
import pytest

from model.candidate_laws.duet import candidate
from model.candidate_laws.duet import evaluate_law as evaluation
from model.candidate_laws.duet.geometry import face_means
from model.candidate_laws.duet.geometry.source import F
from model.candidate_laws.duet.openwave import (
    additive_work,
    arrival_forecast,
    bridge_field,
    circuit_clock,
    circuit_memory,
    circuit_return,
    clock_limit,
    clock_phase,
    coherent_transfer,
    cut_current,
    delayed_choice,
    distant_clock,
    electric_identity,
    face_moments,
    final_work,
    first_light,
    four_phases,
    free_probe,
    histories,
    holder_rate,
    split_exit,
    joint_phase,
    joint_phase_sample,
    late_pair,
    locator,
    many_signs,
    meeting_phase,
    outside_tick,
    outside_work,
    paid_clocks,
    paid_decay,
    paid_incoming,
    paid_launch,
    paid_relay,
    paid_stream,
    paid_strict,
    paired_exits,
    phase_lapse,
    phase_limit,
    plateau_wave,
    polarized_release,
    quiet_arms,
    quiet_decay,
    quiet_echo,
    quiet_rank,
    quiet_wave,
    real_transfer,
    refund_probe,
    relay_depth,
    release_clock,
    release_link,
    release_sample,
    remaining_listener,
    remaining_pair,
    repeated_release,
    return_memory,
    return_reference,
    reunion,
    rim_phase,
    ring_gate,
    ring_locality,
    route_phase,
    second_meeting,
    second_phase,
    second_question,
    second_sample,
    second_witness,
    split_release,
    sectors,
    shared_class,
    trip_ticks,
    triplet_memory,
    turn_memory,
    two_clocks,
    upper_order,
)
from model.candidate_laws.duet.receipts import same


def test_scorecard_and_observer_records():
    result = evaluation.evaluate()
    assert result["candidate"] == "duet"
    assert all(r["evidence"] for group in result["requirements"] for r in group["criteria"])
    for path, content in evaluation.outputs(result).items():
        assert path.read_text(encoding="utf-8") == content


def test_receipt_roundoff_does_not_hide_different_readings():
    recorded = {"counts": [17, 31], "p": 0.125}
    assert same({"counts": [17, 31], "p": 0.125000000001}, recorded)
    assert not same({"counts": [16, 32], "p": 0.125}, recorded)
    assert not same({"counts": [17, 31], "p": 0.126}, recorded)
    assert not same({"counts": [17, 31], "p": float("nan")}, recorded)
    assert not same({"counts": [17, 31]}, recorded)


def test_moving_clock_and_fixed_opportunity_control():
    result = json.loads(holder_rate.RECEIPT.read_text())
    assert result["old"]["upper"] < .021 and result["new"]["upper"] < .013
    assert result["new_lag"]["spacing_direction_receiver"][1] == 1100
    assert result["fixed"]["fair_left"] > .25 and result["fixed"]["fit_right"] < .001
    with pytest.raises(AssertionError):
        holder_rate.read(0, [["reserve", 0, 0, [0, 1], [1, 1], [2, 1], 3, [7, 6], "transferred"]])


def test_two_clock_forecast_and_geometry_limits():
    r = json.loads(split_exit.RECEIPT.read_text())
    assert np.allclose(r["two_clocks"], np.array([7, 3, 1, -1, -3, -7]) / 12)
    assert .45 < r["trials"]["mean"][0] < r["population"][0] < .48
    assert min(r["charts"]) > .63 and r["transverse"]["prediction"] > .038
    assert abs(split_exit.chart(r["folded_fit"], True) - r["population"][0]) < 1e-9
    assert r["changed_reunion"] > .06 and r["joint_gap"] > .005
    assert r["mean_ties"] == 75 and r["second_ties"] == 90
    with pytest.raises(AssertionError):
        split_exit.invert(np.eye(20), .5 * np.eye(20), np.zeros(20), np.ones(20))


def test_reunion_detector_and_nearest_home_control():
    from .openwave import caps, nearest

    assert nearest.audit()["reported_floor_millionths"] > 576580
    observed = caps.read()
    assert observed["nearest_e_floor"] >= 334
    assert observed["bins"] == [11, 13, 9, 37, 21, 46, 103]


def test_work_reader_reversal_and_blank():
    from .openwave.writer import paths, reader

    edge, *others = paths.edges()
    i, j = edge
    quiet = [(e, 1, 2) for e in others]
    assert reader.decode(quiet + [(edge, 1, 2)])[1] == ()
    assert reader.decode(quiet + [(edge, 0, 6)])[1] == (i, j)
    assert reader.decode(quiet + [(edge, 1, -2)])[1] == (i, j)
    assert reader.decode(quiet + [(edge, 1, 6)])[1] == (j, i)
    with pytest.raises(AssertionError):
        reader.decode(quiet + [quiet[0]])


def test_uniform_holder_clock_limit():
    limits = phase_limit.verify()
    assert limits["ticks_for_one_in_a_thousand"] == 5407


def test_erasing_the_launch_gives_a_two_score_timer():
    p, q, a = 0.82, 0.88, 0.93
    start = np.array([a, 1 - a])
    ready, wait = np.array([p, q]), np.array([1 - p, 1 - q])
    refund = np.array([[a, 1 - a], [1 - a, a]]) @ ready
    for n, m in ((0, 0), (6, 1), (48, 8)):
        timer = (start * ready ** (n + 1) * wait**m) @ refund
        assert abs(return_memory.bill(p, q, a, n, m, False) / timer - 1) < 1e-12
        assert abs(return_memory.bill(p, q, a, n, m) / timer - 1) > 1e-4


def test_reciprocal_clock_controls():
    report = reunion.verify()
    assert report["runs"]["T"]["violations"]["both"]["worst"] == "14/11"
    assert report["doublet_low_reserve"]["ticks"]["longer_carried"] > 0.4


def test_two_clocks_on_shared_faces():
    report = phase_lapse.verify()
    for start in (0, 2):
        low, high = report["panels"][start : start + 2]
        ratio = high["per_question_from_motion"] / low["per_question_from_motion"]
        assert abs(ratio - report["phase_ratio"]) < 1e-5
        assert report["ready_ratio"] - ratio > 5e-4


def test_face_calibration_without_supplied_populations():
    result = face_moments.verify()
    assert abs(result["phase_ratio"] - 0.9687223907) < 1e-9
    for arm in result["panels"]:
        assert arm["max_refund_error"] < 1e-11
    for name in ("native", "unrestricted"):
        changed = deepcopy(result)
        weights = changed["panels"][0]["third_rate"][name]["weights"]
        weights[0] += 1e-11
        weights[1] -= 1e-11
        with pytest.raises(ValueError, match="first moment"):
            face_moments.comparison(changed)
    changed = deepcopy(result)
    changed["panels"][0]["native_refunds"][6] += 1e-8
    assert not same(face_moments.comparison(changed), face_moments.comparison(result))


def test_trip_ticks_at_matched_prices():
    report = trip_ticks.verify()
    assert [panel["lender"] for panel in report["panels"]] == [1, 4]
    for panel in report["panels"]:
        assert [a["material_ticks"] for a in panel["arms"]] == [6, 7]
        assert [a["trip_ticks"] for a in panel["arms"]] == [2, 3]
        for arm in panel["arms"]:
            held = next(row for row in arm["withheld"] if row["index"] == 13)
            assert abs(held["observed"] - held["same_population_other_time"]) > 0.008


def test_turn_memory_at_fixed_score():
    witness = turn_memory.verify()
    for panel in witness["panels"]:
        contrast = [arm["minus"] - arm["plus"] for arm in panel["controls"]]
        np.testing.assert_allclose(contrast, [-0.5, 0, 1, -1, 1, -0.5], atol=2e-12)
    assert witness["witness"]["exact_homogeneous"] == 24


def test_upper_turn_order_before_cancellation():
    result = upper_order.verify()
    a, b = result["panels"][0]["distinct_port"]
    assert abs(a["before_tags"] - b["before_tags"]) < 1e-14
    assert b["phase4"] - a["phase4"] > 0.028
    for row in (a, b):
        fixed = row["protected_placement"]
        assert abs(fixed["phase4_per_opening"] / fixed["before_tags"] - row["phase4"]) < 1e-12


def test_additive_energy_controls():
    report = additive_work.verify()
    assert report["linear_system"]["altered_bills"] == [60, 24, 30]
    changed = report["comparisons"][0]
    assert changed["bright"]["work_ground"] - changed["dark"]["work_ground"] > 0.038
    assert abs(changed["bright"]["launch"] - changed["dark"]["launch"]) < 1e-13


def test_work_reverses_on_the_same_transit():
    report = cut_current.verify()
    a, b, c = report["rows"][:3]
    assert [case["from_collectors"][1] for case in (a, b, c)] == [-1, 0, 1]
    np.testing.assert_allclose(a["complete"], c["complete"], rtol=1e-11, atol=0)
    assert report["moments"][0]["parallel"] < 0 < report["moments"][2]["parallel"]


def test_first_turn_and_free_clock_have_different_limits():
    data = clock_limit.verify()
    low, high = data["prediction"]["late_ready_minus_wait"]
    assert 0.0069 < low < high < 0.011
    for panel in paired_exits.verify()["panels"]:
        assert panel["fair_setting"]["covariance"] < -1e-4


def test_two_gaps_at_both_ends_of_a_return():
    panels = four_phases.verify()["panels"]
    late, reverse = panels["home_waits"], panels["traveller_waits"]
    assert (late["home_trip"], late["traveller_trip"]) == (3, 4)
    assert (reverse["home_trip"], reverse["traveller_trip"]) == (6, 1)
    assert sum(arm["held_traveller_answers"] for arm in panels.values()) == 660
    for arm in panels.values():
        assert abs(arm["measured"] - arm["one_more"]) > 0.005


def test_real_transfers_and_the_fine_grid_control():
    result = real_transfer.verify()
    assert result["mixed_bill"] == {"total": "1", "edge": "5/3"}
    for row in result["trials"]:
        assert (row["costs"][0] == row["costs"][1]) == (row["share"] == "1/2")
        if row["share"] == "1/2":
            assert row["price_grid"] == 8
            assert row["recovered"] == (["1/2"] if row["source"] == 1 else ["-1/2"]) * 2


def test_free_movement_requires_an_opposite_source():
    result = free_probe.verify()
    for row in result["preparations"]:
        opposite = row["probe"] != row["source"]
        assert (row["hit_lower_bound"] >= 2.466e-6) == opposite
    assert result["orientation_control"]["orientations"] == 240
    assert all(row["all_history_hit"] == 0 for row in result["absent_source"])


def test_complementary_payments_need_the_work_detector():
    graph = candidate.graph()
    a, b = many_signs.survey_pair(graph, many_signs.neighbors(graph[0]), *many_signs.TEN_EACH)
    assert a["payments"] == b["payments"]
    assert a["attendance_edge"] == b["attendance_edge"] == [1, 2]
    assert (a["cut_charge"], b["cut_charge"]) == (4, -1)
    assert (a["work_at_high"], b["work_at_high"]) == (1, 0)


def test_exterior_phase_reads_displacement_and_retains_the_opening_ambiguity():
    r = rim_phase.verify()
    assert len({tuple(rim["homes"]) for rim in r["certificate"]["rims"]}) == 3
    rows = {a["writer"]: a for a in r["rows"] if a["probe"] == -1 and a["orientation"] == 1}
    assert [rows[k]["decoded_walk"] for k in ["live", "detour", "rewrite"]] == [-2, 4, 10]
    assert [rows[k]["decoded_cut"] for k in ["live", "short", "placed", "return"]] == [1, 1, 0, 0]


def test_own_return_predicts_work_without_either_sign():
    r = return_reference.verify()
    refs = [a["contrasts"] for a in r["rows"] if a["writer"] == "blank"]
    probes = [a for a in r["rows"] if a["writer"] == "rewrite" and a["source"] == 1]
    results = [return_reference.recover(p["contrasts"], refs, r["theta"]) for p in probes]
    assert [p["work"] for p in results] == [[4, 44], [44, 4]]
    assert [p["external"] for p in results] == [10, 10]
    # Reversing the row order on every table reverses the time convention.
    # The probe-relative work response is unchanged.
    def flip(data):
        return [d[::-1] for d in data]

    for p in probes:
        value = return_reference.recover(flip(p["contrasts"]), list(map(flip, refs)), r["theta"])
        assert value["work"] == p["paid"] and value["external"] == -10
    with np.testing.assert_raises(ValueError):
        return_reference.sign([[0.1, 0.1], [0.2, 0.2]])


def test_later_tick_at_fixed_prices_needs_a_prior_turn():
    panels = second_question.verify()["panels"]
    for row in panels:
        assert abs(row["positive"]["replay"] - row["positive"]["second"]) < 1e-12
        if row["receiver"] in (1, 13) or row["third"] in (1, 13):
            assert abs(row["contrast"]) < 1e-13
        else:
            assert 1.53e-7 < row["contrast"] < 1.54e-7


def test_same_release_probability_allows_different_work_and_tick_readings():
    result = release_clock.verify()
    for item in result["rows"]:
        delta = item["contrast"]
        if item["third"] == 4:
            assert 4.46e-5 < delta["released"] < 4.48e-5
        else:
            assert abs(delta["released"]) < 1e-13
        assert delta["work_one_given_release"] > 0.028
        assert delta["second"] < -1e-4
    sample = release_sample.verify()
    arms = result["rows"][-2]["arms"]
    expected = arms[0]["joint_work"][1] - arms[1]["joint_work"][1]
    assert abs(sample["difference"] - expected) < 3 * sample["standard_error"]


def test_unpaid_load_comparison_and_payment_can_have_opposite_effects():
    result = outside_tick.verify()
    target, axis, near, far = result["rows"]
    assert target["delta_direct"] < 0 < target["delta_payment"]
    assert target["check"]["contrast"] + target["check"]["tail"] < 0
    assert axis["check"]["contrast"] - axis["check"]["tail"] > 0
    assert abs(axis["delta_direct"]) < 1e-20
    assert near["delta_direct"] == far["delta_direct"] == 0
    assert result["matched"]["per_opening"] < -2.6e-8


def test_two_outside_listeners_have_a_transient_response():
    result = two_clocks.verify()
    assert [row["home"] for row in result["listeners"]] == [2, 5]
    for row in result["listeners"]:
        assert row["per_opening"][0] > 5e-7
        assert row["late_contrast"] == 0
        assert abs(row["late"] / row["matched_given_release"] - 0.86209914) < 1e-8


def test_a_second_answer_after_a_late_mark_can_identify_the_same_neighbour():
    result = late_pair.verify()
    first, second = result["listeners"]
    assert first["two_given_T_D"] == second["two_given_T_D"]
    assert first["two_given_T_D"][0] - first["two_given_T_D"][1] > 1e-6
    assert first["contrast"] < -5e-7
    tilted, axial, near, far = result["controls"]
    assert tilted["contrast"] > axial["contrast"] > 0
    assert near["contrast"] == far["contrast"] == 0


def test_both_witnesses_switch_on_the_separate_positive_control():
    data = json.loads(shared_class.RECEIPT.read_text())
    table = shared_class.calibrate()
    assert same(table, data["table"])
    bound = 2 * max(row["affinity"] for row in table)**data["questions"]
    assert same(bound, data["disagreement"]) and bound < 0.000185
    assert [(r["source"], r["seed"]) for r in data["trials"]] == shared_class.PLAN
    for row in [*data["trials"], data["conditioned"]]:
        assert [w["home"] for w in row["witnesses"]] == [2, 5]
        for witness in row["witnesses"]:
            entries = [
                (n, bit)
                for n, counts in enumerate(witness["wait_ready"])
                for bit, count in enumerate(counts)
                for _ in range(count)
            ]
            decoded = shared_class.read(entries, table)
            assert same(decoded, {k: witness[k] for k in decoded})
            assert decoded["decision"] == ("D" if row is data["conditioned"] else "T")


def test_second_cancellation_budget_and_outside_receiver():
    # The full evaluator rebuilds both exhaustive checks.
    census = json.loads(second_meeting.RECEIPT.read_text())
    assert [r["both"] for r in census["counts"]] == [160, 258, 300, 306]
    assert "6,2" in census["minimum"]["2"] and "2,6" in census["minimum"]["0"]
    cases = json.loads(final_work.RECEIPT.read_text())["trials"]
    assert [r["halves_to_11"] for r in cases] == [6, 16, 2, 4, 14, 2, 4, 2]


def test_prices_hidden_from_one_listener_on_unrestricted_histories():
    result = outside_work.verify()
    rows = result["rows"]
    assert sum(r["openings"] for r in rows) == 258
    assert [r["halves"] for r in rows] == [2, 4, 6]
    for r in rows:
        assert 0 < r["ticks_above"] < r["questions_above"]
        assert abs(r["questions_above"] - r["halves"] / (19 + r["halves"])) < 1e-14
    assert rows[0]["triplet"] < rows[-1]["doublet"]
    for key in ("triplet", "doublet"):
        assert rows[0][key] > rows[1][key] > rows[2][key]


def test_late_choice_keeps_every_miss_and_tracks_payment():
    choice = delayed_choice.verify()
    release = polarized_release.verify()
    assert choice["trials"] == release["trials"] == 8192
    live = choice["live"]
    assert live["right"] + live["miss"] == live["tested"] == 3616
    assert live["no_departure"] + live["tested"] + choice["cross"]["tested"] == 8192
    assert live["score"] - live["radius99"] > choice["classical"]
    for name in ("cross", "control", "control_cross"):
        row = choice[name]
        assert row["score"] + row["radius99"] < choice["classical"]
    assert release["reverse_hits"] == 0
    assert (
        release["no_release"]
        == live["no_departure"] + live["miss"] + choice["cross"]["miss"]
    )
    for name in ("aligned", "crossed"):
        group = release[name]
        for key in ("release_gap", "all_gap"):
            gap = group[key]
            assert abs(gap["observed"] - gap["predicted"]) < gap["radius99"]
            assert (gap["one_sided_exact"] < 0.001) == (name == "aligned")
    assert release["clock_gap"]["one_sided_exact"] < 3e-8


def test_count_returns_through_payment():
    data = relay_depth.verify()
    arms = data["arms"]
    assert arms["two"]["shape"] > 0 > arms["one"]["shape"]
    assert arms["two"]["score"] > 9 / 16 > arms["one"]["score"]
    assert arms["two"]["e_value"] > 20 > arms["one"]["e_value"]
    two, one = (data["prediction"][m] for m in ("two", "one"))
    assert abs(two["stable"] - one["stable"]) < 0.0005
    assert abs(two["ticks"] - one["ticks"]) < 0.005
    assert two["zero"] + 0.08 < one["zero"]
    for m, probabilities in data["prediction"].items():
        score = 1.5 * probabilities["one"] + 0.5 * probabilities["many"]
        assert (score > 9 / 16) == (m == "two")
    # Failed contacts and out-of-order records must not create stable returns.
    def mark(n, tick, answer, outcome, amount=0):
        return ["face", 8, 0, [18], [n], [tick], [answer], outcome, [amount]]

    records = [
        mark(1, 1, "ready", "stable"),
        mark(2, 1, "wait", "waiting"),
        mark(3, 2, "ready", "waiting"),
        mark(4, 3, "ready", "stable"),
        mark(5, 4, "ready", "released", 2),
    ]
    assert relay_depth.listen(records[::-1]) == (1, 3)
    with pytest.raises(AssertionError):
        relay_depth.listen(records[:-1])
    with pytest.raises(AssertionError):
        relay_depth.listen(records[1:])


def test_coherent_triplet_beats_both_lower_rank_bounds():
    panel = json.loads(coherent_transfer.RECEIPT.read_text())
    assert panel["rank"] == 10 and panel["quantum_rank_lower"] == 3
    assert panel["dephased"] < panel["rank_one_bound"] < panel["rank_two_bound"]
    assert panel["rank_two_bound"] < panel["fidelity"] < 1
    assert panel["max_log10"] < -17
    np.testing.assert_allclose(panel["forecast"], panel["measured"], rtol=0, atol=1e-12)


def test_terminal_phases_predict_a_move_only_in_the_single_pair_panel():
    evidence = json.loads(electric_identity.RECEIPT.read_text())
    assert evidence["writer_pairs"] == 306 and len(evidence["routes"]) == 12
    cases = evidence["cases"]
    assert cases["detour"]["recovered"] == cases["short"]["recovered"]
    assert cases["detour"]["first_move"] == [0, 0]
    assert cases["short"]["first_move"][0] > 0.018
    a, b = cases["pair_A"], cases["pair_B"]
    assert a["path_sums"] == b["path_sums"]
    assert a["gate_signs"] != b["gate_signs"]


def test_clock_predicts_phase_and_a_retry_after_a_wait():
    table = json.loads(clock_phase.RECEIPT.read_text())
    assert table["edges"] == 30
    assert len(table["cases"]) == 9
    for case in table["cases"].values():
        assert len(case["terminal"]) == 12
        np.testing.assert_allclose(case["terminal"], case["predicted"], atol=1e-11, rtol=0)
    assert abs(table["clocks_at_two"] - np.exp(-1 / 16)) < 1e-12
    wait = table["wait"]
    assert abs(wait["prediction"] - wait["retry_A"]) < 1e-12
    assert abs(wait["unchanged_ratio"] - wait["retry_A"]) > 1e-4
    assert abs(wait["reset"] - wait["retry_A"]) > 1e-3


def test_remote_clock_pairs_and_first_receipt_bands():
    clock = json.loads(distant_clock.RECEIPT.read_text())
    pair = clock["pairs"]
    assert pair["D"][1] < clock["threshold"] < pair["iid"][0] < pair["T"][0]
    assert clock["four_answer_gap"] > 6.411e-12
    timing = json.loads(first_light.RECEIPT.read_text())
    assert timing["distinguishable"] == [[6], [14, 19], [20]]
    bands = timing["bands"]
    assert len(bands) == 6
    for band in bands:
        assert band["score"][1] < band["preloaded"][0] < band["independent"][0]
    assert len({tuple(s["bands"][:3]) for s in timing["sources"]}) == 20


def test_refusals_predict_a_funded_arrival():
    forecast = arrival_forecast.verify()
    for size in ("primary", "shorter"):
        assert forecast[size]["DD_lower"] > 0.946
        assert forecast[size]["TT_upper"] < 0.856
        assert forecast[size]["first_score_DD_lower"] > 0.036
        assert forecast[size]["first_score_TT_upper"] < -0.035
        assert forecast[size]["twelve_listener_waits_upper"] < 4.1e-9
    assert forecast["primary"]["disagreement"] < 6e-10
    forecast_T, forecast_D = forecast["contacts"]
    assert forecast_D["arrival"] - forecast_T["arrival"] > 0.09


def test_circuit_renewal_separates_the_two_labels():
    renewal = circuit_return.verify()
    plus, minus = (renewal["ideal"][s] for s in "+-")
    assert minus[0] - plus[0] > 2 * renewal["error_per_arm"] + renewal["quiet_lower"]
    assert minus[1] - plus[1] > 2 * renewal["error_per_arm"] + renewal["private_lower"]
    assert renewal["log10_support_lower"] < renewal["log10_support_upper"] < -400
    assert renewal["ideal_D"][0] > minus[0]


def test_face_marker_balances_the_three_hold_orders():
    """Count interleavings from the restored ledger through the closing face."""
    def orders(contacts):
        previous, requirements = {}, []
        for index, homes in enumerate(contacts):
            parents = {previous[h] for h in homes if h in previous}
            requirements.append(sum(1 << k for k in parents))
            previous.update(dict.fromkeys(homes, index))

        @cache
        def count(done):
            if done == (1 << len(contacts)) - 1:
                return 1
            return sum(
                count(done | (1 << k))
                for k, needed in enumerate(requirements)
                if done & needed == needed and not (done >> k) & 1
            )

        return count(0)

    graph = candidate.graph()

    def interleavings(word, sign):
        sim = circuit_return.checkpoint(graph, 1)
        contacts = []
        compare = sim.compare

        def record(op, *args, **kwargs):
            contacts.append(tuple(sim.actors(op)))
            return compare(op, *args, **kwargs)

        sim.compare = record
        circuit_return.prepare(sim, word, circuit_return.WAITS, False)
        circuit_clock.circuit(sim, sign, False)
        marker = contacts.index(tuple(sim.face_homes[0]))
        return orders(contacts), orders(contacts[:marker] + contacts[marker + 1 :])

    for sign in "+-":
        live, removed = zip(*(interleavings(w, sign) for w in circuit_return.WORDS))
        assert live[0] == live[1] == live[2]
        assert removed[0] == removed[1] < removed[2]


def test_circuit_clocks_at_fixed_prices():
    record = circuit_clock.verify()
    for k in ("travel", "prices"):
        assert record["plus"][k] == record["minus"][k]
    fwd, rev, fr, rf, *other = record["rows"]
    assert rev["quiet"] - fwd["quiet"] > 9e-6
    assert fr["quiet"] - rf["quiet"] > 5e-6
    assert rev["p17"] - fwd["p17"] > 3e-8
    assert other[1]["p17"] < other[0]["p17"]
    assert np.ptp([r["quiet"] for r in other[-4:]]) < 1e-14


def test_circuit_memory_at_zero_winding():
    record = json.loads(circuit_memory.RECEIPT.read_text())
    assert all(w.count("+") == w.count("-") == 3 for w in record["words"])
    assert record["held"] not in record["calibration"]
    assert abs(record["forecast"] - record["replay"]) < 2e-12
    singular = np.linalg.svd(record["ratios"], compute_uv=False)
    assert singular[9] > 2e-11 and singular[10] < 1e-14
    assert record["log10_local_match"] < -470


def test_ring_phase_and_edge_readings():
    field = json.loads(bridge_field.RECEIPT.read_text())
    reach = json.loads(ring_locality.RECEIPT.read_text())
    assert field["counts"]["one_cycle"] == len(reach["rings"]) == 16
    phase = json.loads(release_link.RECEIPT.read_text())
    assert abs(phase["inferred_angle"] + 5 / 18) < 1e-12
    refund, rewrite, reverse = phase["contrast_matched"][2]
    assert refund < rewrite < reverse
    wave = json.loads(plateau_wave.RECEIPT.read_text())
    assert wave["test_order"] == ["plus", "minus", "plus_minus_difference"]
    for mesh in ("pentagons", "triangles"):
        assert len(wave["tests"][mesh]) == 3
        assert all(t["unit_second_change"] for t in wave["tests"][mesh])


def test_remaining_pair_and_local_decision():
    support = remaining_pair.verify()
    decision = remaining_listener.verify()
    assert decision["unfinished"] == support["openings"] == 48
    assert decision["one_pair_ledgers"] == support["post_ledgers"] == 1504
    assert support["overlap"]["0"] == 6
    for c, signs in ((3, [-3, 3]), (4, [])):
        case = next(x for x in support["cases"] if x["c"] == c and x["d"] == 10)
        assert sorted(r["contrast"] for r in case["releases"]) == signs
    assert [10, 11, 6] in decision["fixed_contacts"]


def test_free_release_signs_spacing_and_transfer():
    bounds = repeated_release.verify()
    assert bounds["nodes"] == 8855 + 7 * 210 + 26
    assert min(bounds["positive_per_10000_low"]) > 0
    assert max(bounds["positive_per_10000_high"]) < 10000
    split = split_release.verify()
    assert split["delivery_lower"] > split["retention_lower"] > 1.52e-8
    assert split["native_sequences"] == 60


def test_second_phase_controls_and_free_score():
    data = json.loads(second_phase.RECEIPT.read_text())
    assert data["blocked"] == 4 and len(data["rows"]) == 20
    blank, plus, minus = [
        r for r in data["rows"] if r["probe"] == 1 and r["bit"] == 0 and r["price"] == 4
    ]
    assert plus["same"][1] < 0 < minus["same"][1]
    assert np.allclose(plus["opposite"], minus["opposite"], atol=1e-13, rtol=0)
    assert plus["match"] * abs(plus["same"][1] - blank["same"][1]) / 2 > 1.17e-7
    sample = second_sample.verify()
    assert sample[0]["product"] + sample[0]["conditional_radius"] < 0
    assert sample[1]["product"] - sample[1]["conditional_radius"] > 0
    bound = second_witness.verify()
    control, a, b = bound["rows"]
    assert abs(control["witness"] - bound["visibility"]) < 1e-13
    assert min(a["witness"], b["witness"]) > bound["visibility"] + 0.17


def test_two_routes_with_shared_clocks_and_different_rotations():
    rows = json.loads(route_phase.RECEIPT.read_text())["cases"]
    assert len(rows) == 12
    for r in rows:
        if r["case"] == "left":
            assert r["minus"]["end"] == 15 and r["indices"] == [0, 0]
            assert r["same"][1] < -0.07
            continue
        assert r["plus"]["ticks"] == r["minus"]["ticks"]
        if r["case"] == "cross":
            assert r["credit"] == 1 and r["minus"]["waits"] == 1
            assert r["indices"] == [r["field"], -r["field"]]
        else:
            p, n = r["case"]
            assert r["indices"] == [2 * r["field"] + p + n, n - p]


def test_paid_strict_information_left_in_two_records():
    rows = paid_strict.verify()["rows"]
    v = 2 * np.sqrt(22) / 13
    for sign, cases in rows.items():
        weights = np.array([a["tag_mass"] for a in cases])
        error = weights.min(axis=0).sum() / weights.sum()
        assert abs(error - (1 - v) / 2) < 1e-14
        a = cases[0]
        assert (a["lower_weight"] > 0.3) == (sign == "plus")
        assert abs(a["per_opening"] - a["payment"] * a["matched"] / 125) < 1e-18
    for key in ("questions", "ticks"):
        assert rows["minus"][0]["late"][key] - rows["plus"][0]["late"][key] > 4e-5


def test_paid_donor_from_one_receivers_record():
    # Inspect only incoming offers at Q=3.5 where the receiver itself ticks.
    events, streams, _ = histories.read_archive()
    attempts, hits, links = 0, 0, set()
    for h, stream in enumerate(streams):
        for key in stream:
            row = events[key]
            if row["kind"] != "reserve":
                continue
            a = row["choice"]
            if row["homes"][1 - a] != h or row["before"]["reserve2"][a] != 7:
                continue
            if row["quantum"][1 - a]["answer"] != "ready":
                continue
            links.add((row["homes"][a], h))
            attempts += 1
            hits += row["after"]["reserve2"][1 - a] > row["before"]["reserve2"][1 - a]
    assert (attempts, hits, len(links)) == (117, 103, 50)
    p = np.exp((candidate.GAMMA - 3.5) / 16)
    tail = sum(comb(116, i) * p**i * (1 - p) ** (116 - i) for i in range(103))
    assert 0.00378 < tail < 0.00379
    q = p * np.exp((candidate.GAMMA - 3) / 16) / 200
    assert 2.0**102 * (1 - q / 2) ** 100000 < 1e-60
    u = q * (1 - p) / (p * (1 - q))
    missed = sum(comb(27046, i) * u**i * (1 - u) ** (27046 - i) for i in range(14))
    assert abs((1 - missed) - 0.01450246) < 1e-8
    # Exact comparison with two Bernoulli envelopes for 1024 attempts per link.
    assert np.exp(-2.5 / 16) < 0.856 < 0.946 < p
    for q, errors in ((856, range(930, 1025)), (946, range(930))):
        numerator = sum(comb(1024, k) * q**k * (1000 - q) ** (1024 - k) for k in errors)
        assert 60 * numerator * 10**6 < 21 * 1000**1024
    assert (paid_stream.LENGTH, paid_stream.THRESHOLD) == (1024, 930)
    assert paid_stream.verify() == {
        "D": {"hits": 965, "call": "D"},
        "T": {"hits": 862, "call": "T"},
    }


def test_paid_incoming_same_clock_word_and_crossed_payees():
    # Only the contacts at 0 or 1 matter here. Average the other filters.
    g, m, d = np.exp((np.array([0, 1, candidate.GAMMA]) - 3) / 16)
    r = np.exp(-1 / 32)
    h = g + (m - g) * 6 * (2 - np.sqrt(3)) / 25
    a = np.pi / 6
    for sign in (1, -1):
        u = candidate.pulse(1, -sign * a)[1:3, 1:3]
        rows = np.array([candidate.pulse(p, a)[0, 1:3] @ u for p in (5, 0)])
        x, y = [np.trace(rows.conj().T @ rows @ p).real for p in paid_launch.PAULI[:2]]
        phase = (-y + 1j * x) / np.hypot(x, y)
        for bit in (0, 1):
            scores = np.zeros((2, 2, 2))
            for arm, relative in enumerate((phase, -phase)):
                vector = np.array([1, relative]) / np.sqrt(2)
                for i, first in enumerate((4, 6)):
                    low = abs(rows[i] @ vector) ** 2
                    source = r * (low * g**2 + (1 - low) * m**2)
                    for j, second in enumerate((4, 6)):
                        s = paid_incoming.arrival(sign, vector)[0]
                        prob = 6.5 / 125**3
                        for home, choice, kind, outcome in (
                            (first, bit, "load", "quiet"),
                            (second, 0, "reserve", "transferred"),
                            (1, 0, "reserve", "empty_reserve"),
                        ):
                            op = paid_incoming.event(s, (0, home), choice, kind)
                            rec, answers = s.compare(op, paid_incoming.Branch((0, 0)))
                            assert rec["outcome"] == outcome
                            prob *= np.prod([ans["probabilities"][0] for ans in answers])
                        scores[arm, i, j] = prob
                        pred = 6.5 / 125**3 * r * m * g * source * d * (h if i == j else g)
                        assert abs(prob - pred) < 1e-19
            np.testing.assert_allclose(scores[0], scores[1, ::-1, ::-1], rtol=1e-13, atol=0)
            conditional = scores / scores.sum(axis=2, keepdims=True)
            np.testing.assert_allclose(conditional[0], conditional[1], rtol=1e-13, atol=0)
            p6 = scores[:, :, 1].sum(axis=1) / scores.sum(axis=(1, 2))
            expected = 1.96241528e-6 if sign == 1 else 4.94688282e-6
            assert abs(p6[0] - p6[1] - expected) < 1e-13
            assert abs(scores[0].sum() - 5.75793711693e-6) < 1e-16
            assert abs(conditional[0, 0, 0] - h / (g + h)) < 1e-14


def test_paid_incoming_matching_ticks_refund_and_later_marker():
    for sign, split in ((1, 7.961915e-7), (-1, 3.313665e-7)):
        sim = paid_incoming.arrival(sign, [0, 1])[0]
        table = paid_launch.responses(sim)
        mark = paid_incoming.marker(sim)
        axis = np.cross(table[1, 1:], mark[:, 1:].sum(axis=0))
        axis /= np.linalg.norm(axis)
        block = sum(c * p for c, p in zip(axis, paid_launch.PAULI, strict=True))
        rows = []
        for v in np.linalg.eigh(block)[1].T[::-1]:
            vector = candidate.pulse(1, sign * np.pi / 6)[1:3, 1:3] @ v
            _, ray, _, chance = paid_incoming.arrival(sign, vector)
            assert abs(chance - 0.027914030574) < 1e-12
            rows.append(paid_incoming.row(table, mark, ray))
        a, b = rows
        for key in ("ticks", "refund"):
            assert abs(a[key] - b[key]) < 1e-12
        for key in ("1", "marker"):
            assert abs(sum(a[key]) - sum(b[key])) < 1e-12
        assert abs(sum(a["marker"]) - 0.000116455913114) < 1e-12
        assert abs(a["questions"] - b["questions"]) > 1e-5
        assert a["direction"] < 0 < b["direction"]
        assert abs(a["six_given_marker"] - b["six_given_marker"] - split) < 2e-10


def test_paid_relay_and_stable_cell_exclusion():
    launch = paid_launch.verify()
    relay = json.loads(paid_relay.RECEIPT.read_text())
    for panel in ("matched", "held"):
        for sign in ("plus", "minus"):
            arm = relay[panel][sign]
            diff = arm["6"]["first_tick"] - arm["4"]["first_tick"]
            assert abs(diff - relay["gain"] * launch[panel][sign]["direction"]) < 1e-14
    clocks = json.loads(paid_clocks.RECEIPT.read_text())
    decay = json.loads(paid_decay.RECEIPT.read_text())
    assert clocks["payments"][2][1] > 1.91e-6
    for bounds in decay["launch"]["three_T"].values():
        for d, stride, floor in ((11, 800000, 9.3e-10), (61, 1200000, 8.28e-25)):
            late = bounds[f"at_{stride}"]
            assert (1.91e-6 - (2**d - 1) * late) / 2**d > floor


def test_quiet_local_readers_and_the_signed_turn_control():
    data = quiet_arms.verify()
    assert data["third_differences"] == [0.226, 0.253]
    for row in data["listeners"]:
        assert set(row["replies"]) == {f"{a}{b}{c}" for a in "RW" for b in "RW" for c in "RW"}
        # The receipt rounds each response to .001 and the unit axis to
        # 1e-7. collect() checks the null on the unrounded probabilities.
        response = np.array(row["second"][1:])
        axis = np.array(data["blind"])
        rounding = 0.0005 * np.linalg.norm(axis, 1) + 5e-8 * (np.linalg.norm(response, 1) + 0.0015)
        assert abs(response @ axis) <= rounding
        assert row["third"][1:] @ axis > 0.22
    plus, minus = data["control"]["arms"]
    assert plus["pooled"] - minus["pooled"] > 1e-7
    assert max(abs(x - y) for x, y in zip(plus["matched"], minus["matched"], strict=True)) < 1e-12
    assert abs(plus["either"] - minus["either"]) < 1e-12


def test_quiet_recurrence_and_observer_resolution():
    echo = quiet_echo.verify()
    assert echo["path"] == [0, 6, 15]
    assert echo["rank"] == 2
    phase = echo["rows"][1]
    assert phase["joint_bounds"][0] > 0 > phase["third_bounds"][1]
    loss = quiet_decay.verify()
    assert sum(g["pivots"] for g in loss["certificates"].values()) == 189
    assert min(g["smallest_pivot"] for g in loss["certificates"].values()) > 2e-5
    # QUIET_MEMORY. Every averaged mark map is invertible, even though
    # ignoring many marks suppresses fresh contrasts at fixed pattern.
    sim = quiet_arms.opening(candidate.graph())
    p, (ready, wait) = sim.readiness_amplitudes(sim.store_levels(0))
    r = np.outer(ready[:3].conj(), ready[:3])
    assert max(np.max(abs(r - 1)), 1 - p[4]) < 0.18
    assert np.max(abs(r + np.outer(wait[:3], wait[:3]) - 1)) < 0.055
    assert 0.18 + 4 * 0.055 + (1 - np.cos(2 * np.pi / 6)) < 1
    b = 1 / p[:3]
    b /= b.sum()
    assert min(b) > 0.25
    u = b @ p[:3]
    v = b @ ((p[:3] - u) ** 2)
    assert u * (1 - u) + 2 * v / (1 - loss["question_factor"]) < 14.85
    assert min(b) ** (-10) / np.sqrt(2) * loss["tick_factor"] ** 350000 < 7.19e-8
    assert 20 * np.exp(-2048 * (p[4] - p[1]) ** 2 / 2) < 0.0024
    floor = sectors.envelope(384, 362, 3, 976, sectors.F(9814, 10000))
    assert 20 * max(floor["triplet_as_doublet_bound"], floor["doublet_as_triplet_bound"]) < 0.00148
    # Pinch away the coupling between the two scores. A fresh reading
    # then distinguishes initial scores by a fixed amount for all turns.
    for port in (0, 1, 5):
        generator = (candidate.pulse(port, np.pi / 6)[:3, :3] - np.eye(3)) / np.expm1(1j * np.pi / 6)
        generator[0, 1:] = generator[1:, 0] = 0
        z, a = np.linalg.eigh(generator)
        turn = (a * np.exp(1j * z * np.pi / 6)) @ a.conj().T
        meter = np.diag(p[:3])
        np.testing.assert_allclose(turn.conj().T @ meter @ turn, meter, atol=1e-12, rtol=0)
    assert p[1] - p[0] > 0.05


def test_quiet_detector_and_the_stable_cell():
    rank = quiet_rank.verify()
    assert rank["rank"] == 3 and rank["determinant_bounds"][0] > 0
    assert rank["matched_joint_bounds_1e12"][0] > 0.00056
    affine, quadratic = quiet_wave.verify(rank, quiet_decay.verify())["cases"]
    assert affine["contrasts"] == 12 and float(affine["error_above"]) >= 2e-13
    assert quadratic["contrasts"] == 62 and float(quadratic["error_above"]) >= 1.78e-28


def test_quiet_wave_control_includes_the_actual_free_step():
    # Four times the source-free update with h = 1/2 in (E,B) order.
    k = np.asarray(candidate.graph()[1], dtype=object)
    eye = np.eye(50, dtype=object)
    step = np.block([
        [4 * eye[:30, :30] - k.T @ k, 2 * k.T],
        [-2 * k, 4 * eye[:20, :20]],
    ])
    base = step @ step + 16 * eye
    product = step - 4 * eye
    for value in (2, 3, 5):
        product = product @ (base - (8 - value) * step)
    middle = base - 5 * step
    product = product @ (middle @ middle - 5 * (step @ step))
    assert not product.any()
    # A single face circulation, with no static gradient component.
    start = np.r_[k[0], np.zeros(20)].astype(float)
    state = start.copy()
    stride = np.linalg.matrix_power(step.astype(float) / 4, 600000)
    responses = []
    for _ in range(11):
        state = stride @ state
        responses.append(start @ state / (start @ start))
    peak = max(abs(x) for x in responses)
    assert peak > 1 / 2047 > peak * 0.999922**600000


def test_joint_phase_only_survives_in_a_product_of_two_readings():
    data = joint_phase.verify()
    assert 0.00022 < data["minimum_per_release"] < data["bound_per_release"] < 0.332
    first, _, other, reverse = data["readings"]
    assert 4.17e-8 < first["incoming_match"] < 4.19e-8
    for panel in data["readings"]:
        for case in panel["readings"]:
            positive, negative, erased = case["product"]
            assert abs(positive + negative) < 1e-12 and abs(erased) < 1e-12
    assert first["readings"][0]["product"][0] > 0.17
    assert other["readings"][0]["product"][0] > 0.12
    assert reverse["readings"][0]["product"][0] < -0.04
    a = phase_limit.verify()["uniform_factor"]
    eta = joint_phase.ETA
    assert eta**2 * (a * eta)**23 < .001 < eta**2 * (a * eta)**22
    assert eta**4 * a**4542 < .001 < eta**4 * a**4541


def test_calibration_follows_a_single_through_tilt_wait_hold_and_transfer():
    from model.candidate_laws.duet.quantum.instrument import Branch, event

    for index in (0, 3):
        sim, strict = joint_phase.opening(candidate.graph(), 1, 1)
        sim.compare(strict, Branch((0, 0, 0, 0, index, 0)))
        ray = candidate.basis(0)[:, 0]
        for peer, choice, mask in [(4, 1, (0, 0)), (6, 1, (1, 0)), (6, 0, (0, 0)), (6, 1, (0, 0))]:
            row, answers = sim.compare(event(sim, (0, peer), choice), Branch(mask))
            ray, read = joint_phase.follow(sim, row, answers, 0, ray)
        p = answers[-1]["probabilities"]
        assert read is not None and read[0] == 6
        expected = (p[0] - p[3]) / (p[0] + p[3])
        assert abs(joint_phase.X[index] * read[2] - expected) < 1e-12


def test_triplet_forecast_has_an_early_contrast_and_a_late_bound():
    data = triplet_memory.verify()
    assert data["instrument_cases"] == 36
    assert data["forecast"]["questions"] == 3071
    assert data["turns_for_one_in_a_thousand"] == 56357011
    for row in data["movement"]:
        if row["receiver"] == 1:
            assert abs(row["contrast"]) < 1e-12
        else:
            assert 5.89e-6 < row["per_opening"] < 5.91e-6


def test_the_cancellation_remembers_motion_with_the_same_holder_prices():
    data = meeting_phase.verify()["rows"]
    for bit in (0, 1):
        move, stay = [next(row for row in data if row["setting"] == bit and row["route"] == name)
                      for name in ("return", "stationary")]
        assert move["prior_tick_prices"] == stay["prior_tick_prices"]
        assert move["prior_holder_ticks"] == stay["prior_holder_ticks"] == [8, 4]
        assert move["outside_product"][0] < 0 < stay["outside_product"][0]


def test_free_exit_histories_include_all_stops_and_misses():
    sample = json.loads(joint_phase_sample.RECEIPT.read_text())
    assert sample["limit"] == joint_phase_sample.LIMIT == 8
    for i, row in enumerate(sample["arms"]):
        minus, zero, plus = row["minus_zero_plus"]
        n = row["trials"]
        assert row["seed"] == 202622081 + i
        assert n == joint_phase_sample.N == minus + zero + plus
        assert 0 < minus + plus <= row["routes"] < n
        assert (plus - minus) / n == row["observed"]
        assert 0 < row["s"] * row["predicted"] <= (minus + plus) / n
        assert 0 < row["conditional_standard_error"] <= np.sqrt(minus + plus) / n


def test_homecoming_and_empty_are_distinct_at_identical_zero_flux():
    data = locator.verify()
    home = data["trials"]["T"]
    assert home["decoded"] == [0, 1] and not any(home["recovered"])
    assert data["erased"]["decoded"] == [0, -1]
    assert data["empty"]["decoded"] is None
    assert len({tuple(x["locator"]) for x in [home, data["empty"], data["erased"]]}) == 3
    assert data["trials"]["D"]["cut_changes"] == [-1, 1] + [0] * 18


def test_payments_resolve_a_difference_hidden_from_every_face_total():
    arms = refund_probe.verify()["arms"]
    p, s = arms["P"], arms["S"]
    assert p["incidence"] == s["incidence"] and p["face"] == s["face"][::-1]
    for n, detector, direction in ((1, 15, 1), (6, 8, -1)):
        first, second = (a["edges"][n]["relay"] for a in (p, s))
        assert all(o["detector"] == detector for o in first + second)
        assert sum(sum(o["paid"]) for o in first) - sum(sum(o["paid"]) for o in second) == 4 * direction


def test_motion_after_a_closed_circuit():
    result = ring_gate.verify()
    low, high = (panel["responses"] for panel in result["comparisons"])
    assert "moved" not in low["1_to_8"] and "moved" not in low["-1_to_9"]
    assert low["-1_to_8"]["moved"] > 0.16 and low["1_to_9"]["moved"] > 0.16
    assert all(row["moved"] > 0.16 for row in high.values())


def test_joint_clock_readings_at_fixed_individual_rates():
    result = face_means.verify()
    assert result["fixed_means"]["all"]["individual_diagonals_rank"] == 5


def test_face_work_can_change_without_a_ball_crossing():
    """A face and its five diagonal pairs give different regional inventories."""
    law = candidate.ExponentialRepair(np.ones(20, int), *candidate.graph())
    law.reserve2[:] = 6
    law.reserve2[[0, 10]] = 7
    law.energy2 = law.total()
    law.hands[:] = np.eye(5)[4]
    on_face = []
    for i, j in [(10, 15), (15, 6)]:
        before = law.reserve2[list(F)].sum()
        address = law.mesh.pair.tolist().index(sorted((i, j)))
        op = candidate.Opportunity("reserve", address, int(i > j))
        row, _ = law.compare(op, recorded_choices=[{"answer": "ready"}] * 2)
        assert row["outcome"] == "transferred"
        assert law.reserve2[list(F)].sum() - before == int(j in F) - int(i in F)
        assert set(np.flatnonzero(law.reserve2 == 7)) == {0, j}
        on_face.append(int(law.reserve2[list(F)].sum() - 30))
    assert on_face == [0, 0]

def test_settled_endpoint_reader_and_perturbed_bill():
    import gzip
    from .openwave.settled import receivers, terminal

    archive = json.loads(gzip.decompress(terminal.ARCHIVE.read_bytes()))
    # Shortest nonzero path for the nearby detour writer.
    i = next(i for i, (_, path) in enumerate(terminal.selected()) if len(path) == 8)
    rows = json.loads(terminal.experiment((i, 1)))
    assert rows == archive[2 * i]
    probe = [r for r in rows if r[0] == "probe"]
    debit = receivers.endpoints([probe[-1], probe[0]])
    assert debit == receivers.endpoints(probe) != len(probe) - 2
    probe[-1][8][probe[-1][1].index(terminal.Y)] += 1
    assert receivers.endpoints(probe) == debit - 1


def test_after_cancellation_only_sevens_own_tape_is_needed():
    import gzip
    from .openwave.settled import free, receivers

    trials = json.loads(gzip.decompress(free.ARCHIVE.read_bytes()))
    for key, rows in zip(free.keys(), trials, strict=True):
        s, t, _ = key
        if s * t != -1:
            continue
        local = [r for r in reversed(rows) if r[0] == "free" and 7 in r[4]]
        if not receivers.seven(local, t)["refused"]:
            continue
        assert json.loads(free.one(key)) == rows
        assert all(r[1:3] != ["face", 0] for r in local)
        assert receivers.seven(local[::-1], t) == {"stable": 1, "refused": 1}
        # Remove the decisive approval or invalidate a counted tick.
        with pytest.raises(AssertionError):
            receivers.seven(local[1:], t)
        local[0][6][local[0][4].index(7)] += 1
        with pytest.raises(AssertionError):
            receivers.stamps(rows, False)
        break
    else:
        pytest.fail("Missing refusal witness")


def test_settling_during_travel_reverses_the_signed_price():
    from fractions import Fraction
    from .openwave.settled import interleaved

    panel = interleaved.collect()
    for label in ("near", "remote"):
        row = panel[label]
        assert all(Fraction(row["held"]) * Fraction(b) < 0 for b in row["bounds"])
    assert panel["blank"]["bounds"] == ["0", "0"]

def test_a_hidden_payment_is_bracketed_without_a_common_tick():
    from fractions import Fraction as F
    from .openwave.settled import bracket

    result = bracket.verify()
    assert F(result["error"]) == F(213, 134)
    assert F(result["rate"]) == F(37, 30)
    assert [r["index"] for r in result["tight"]] == [121, 155]


def test_turn_order_changes_free_transfer_without_a_phase_label():
    from .openwave.settled import first

    result = first.verify()
    joint, split = (result["ordinary"][name] for name in ("joint", "split"))
    assert abs(joint["prefix"] - split["prefix"]) < 1e-17
    assert joint["ready"] < split["ready"]
    assert joint["move_given_prefix"] < split["move_given_prefix"]
    delta = result["difference"]
    assert delta["native"] == pytest.approx(delta["central_blind"], abs=2e-13)
    assert delta["native"] > 80 * delta["score_blind"] > 0


def test_two_pairs_independent_stopping_rule_and_reordering():
    from .openwave.calorimeter import audit

    data = audit.run()
    assert data == json.loads(audit.HERE.joinpath("audit.json").read_text())
    assert data["counts"]["trials_approvals_suffice"] == 0
    assert data["witness_trial_5"]["static"] == ["-19/15", "-23/15"]


def test_corrected_work_needs_the_neighbour_measurement():
    from .openwave.calorimeter import meter

    data = json.loads(meter.RECEIPT.read_text())
    # Equal total prices and equal squared face contrast at 8→18 and 14→13.
    a, b = [data["trials"][i] for i in (12, 18)]
    assert a["debit"] == b["debit"] and a["features"][:2] == b["features"][:2]
    for weights, equal in (([25, 6, 1], False), ([25, 6, 0], True)):
        x, y = [meter.decode(r["debit"], r["features"], weights) for r in (a, b)]
        assert (x["static"] == y["static"]) == equal


def test_permuting_free_flights_at_a_shared_price():
    from .openwave.calorimeter import order

    order.verify()


def test_free_arrival_masks_the_last_tag_and_ignores_extra_ticks():
    import gzip
    from .openwave.calorimeter import arrival, flight

    books = json.loads(gzip.decompress(flight.ARCHIVE.read_bytes()))
    rows = next(r for _, _, r, _ in books if arrival.observe(r)[5]["departures"])
    p, q, last, y, word, counts = arrival.observe(rows)
    # Holding the setting fixed and changing the answer cannot change either forecast.
    flipped = deepcopy(rows)
    flipped[-1][-1] = 0 if y else 4
    # A ready response at 1 with a refusal at 5 never triggers the port turn.
    extra = rows[:-1] + [[0, rows[-1][1], rows[-1][2], 1, 0]] + [flipped[-1]]
    a, b, c, z, turns, changed = arrival.observe(extra)
    np.testing.assert_array_equal([a, b, c], [p, q, last])
    assert turns == word and z == 1 - y
    assert changed["tick_1"] == counts["tick_1"] + 1
    assert changed["tick_5"] == counts["tick_5"]
    assert q[0] == pytest.approx(q[1], abs=1e-12)
    assert p[0] != pytest.approx(p[1])


def test_arrival_matches_two_native_histories_even_on_a_detour():
    import gzip
    from .openwave.calorimeter import arrival, flight, paired_arrival

    books = json.loads(gzip.decompress(flight.ARCHIVE.read_bytes()))
    for label in (0, 1):
        book = next(b for b in books if b[0] == label and arrival.observe(b[2])[5]["departures"])
        assert max(paired_arrival.paired(book)) < 1e-12


def test_delayed_question_has_a_three_symbol_classical_model():
    from .openwave.calorimeter import memory

    report = memory.verify()
    assert report["totals"]["correct"] == 1609
    assert report["tail"] < 0.0001
    # Every shared-randomness draw uses at most three answer pairs.
    p = np.zeros((4, 2))
    for mapping, weight in report["controls"]["three_symbols"].items():
        assert weight > 0 and len(set(mapping)) <= 3
        for index, symbol in enumerate(map(int, mapping)):
            p[index] += weight * np.array(divmod(symbol, 2))
    np.testing.assert_allclose(p, report["predictions"], atol=1e-12, rtol=0)
    observed = np.where(memory.BITS, p, 1 - p).mean()
    assert observed > 0.79
    # Supplying the previous address together with one stored bit is sufficient.
    for m, word in enumerate(memory.question.WORDS):
        assert list(memory.BITS[m]) == [m // 2, int(word[-1] == "0")]
        assert (word + "000000")[-6:] == "000000"


def test_uncontrolled_cancellation_and_a_previous_address():
    import gzip
    from .openwave.calorimeter import late

    results = late.verify()
    data = json.loads(gzip.decompress(late.run.ARCHIVE.read_bytes()))
    sites, faces, _ = late.arrival.locations()
    previous = np.zeros((2, 2), int)
    questions = np.zeros(2, int)
    direct = late.check_word(())
    no_detour_forecast = 0
    for m, _, records, _ in data:
        y, tag = late.score(records[-1])
        # Only the setting and the local answer are needed for scoring.
        assert late.score([None, None, y, records[-1][-1]]) == (y, tag)
        questions[y] += 1
        first = all(0 not in (faces if r[0] == 1 else sites)[r[1]] for r in records[:-1])
        previous[int(first)] += [1, int(tag == late.BITS[m, y])]
        no_detour_forecast += direct[y, m] if late.BITS[m, y] else 1 - direct[y, m]
    assert questions.tolist() == [1536, 1536]
    assert previous.tolist() == [[2621, 2053], [451, 380]]
    assert previous[:, 1].sum() == results["totals"]["correct"]
    assert no_detour_forecast / len(data) == pytest.approx(0.83526591, abs=1e-7)
    # Conditional upper tail with access to the previous address only.
    tail = np.array([1.0])
    for n, bound in zip(previous[:, 0], (0.75, 0.875), strict=True):
        for _ in range(n):
            tail = np.convolve(tail, (1 - bound, bound))
    assert tail[previous[:, 1].sum() :].sum() == pytest.approx(0.000857202, abs=1e-9)


def test_three_symbol_channel_and_its_boundary():
    from .openwave.calorimeter import late

    for port in range(12):
        a, b = [late.arrival.turn(port, s)[1] for s in (-1, 1)]
        assert abs(a @ b.conj()) ** 2 >= 0.75 - 1e-12
    for u, v in ((0, 0), (1, 1), (0, 0.5), (1, 0.5), (0.72, 0.22), (0.4, 0.9)):
        weights = late.three_symbols(u, v)
        np.testing.assert_allclose(weights.sum(axis=1), 1, rtol=0, atol=1e-13)
    with pytest.raises(AssertionError):
        late.three_symbols(0.1, 0.7)


def test_ready_clock_has_two_detectors_at_equal_attempt_count():
    from .openwave.free_age import refusal, witness

    cases = refusal.check()["cases"]
    a, b, c = cases[:3]
    assert a["quadratures"] == b["quadratures"] != c["quadratures"]
    assert b["attempts"] == c["attempts"] == 2
    assert b["ready"] + 1 == c["ready"]
    assert b["trip"]["ground"] != c["trip"]["ground"]
    assert b["trip"]["ready_at_0"] != c["trip"]["ready_at_0"]
    contrasts = witness.main()["ages"]["25"]
    for field in ["shared", "only_four"]:
        assert contrasts["trip"][field] != contrasts["trip"]["earlier"]
    assert contrasts["holds"]["only_four"] == contrasts["holds"]["earlier"]


def test_independent_native_forecast_on_free_histories():
    from .openwave.free_age import replay
    from .receipts import same

    actual = replay.collect()
    assert same(actual, json.loads((replay.HERE / "replay.json").read_text()))
    assert len(actual["cases"]) == 24
    assert actual["comparisons"] == 1272


def test_upper_price_counts_and_stop_identity():
    from .openwave.free_age import price_calibration, sharp_check
    from .receipts import same

    actual = sharp_check.check()
    assert same(actual, json.loads((sharp_check.HERE / "slope.json").read_text()))
    cal = price_calibration.verify()["calibration"]
    low, high = actual["slope_bounds"]
    assert low < cal["slope"] < high
    assert 2 * cal["per_sign"] == 2
    assert price_calibration.predicted(cal, 2, 4.5) == pytest.approx(cal["ground"])


def test_clock_search_keeps_likelihood_maximum_inside_each_cell():
    from .openwave.free_age import frequency

    coeffs = [np.array([0.31, 0.49j, -0.15]), np.array([0.11j, 0, -0.71, 0.2])]
    blocks = list(frequency.bins(coeffs))
    centres = np.linspace(-3.0, 3.0, 101)
    for h in (0.09, 0.001):
        _, upper = frequency.bound(blocks, centres, h)
        for t in np.linspace(-h, h, 17):
            score, _ = frequency.bound(blocks, centres + t, 0.0)
            assert np.all(score <= upper + 1e-11)


def test_carried_age_receipt_cannot_be_replaced_by_question_rate():
    from .openwave.free_age import alternative, guided

    rescaled = json.loads(alternative.RECEIPT.read_text())["attempts"]
    delayed = json.loads(guided.RECEIPT.read_text())
    assert len(rescaled["bands"]) == 1
    assert delayed["questions"]["bands"] == []
    assert delayed["questions"]["upper_log_gain"] < -np.log(100)
    assert delayed["ready"]["bands"][0][0] < 1 / 16 < delayed["ready"]["bands"][0][1]


def test_signed_offset_is_an_opposite_change_of_clock_rate():
    from .openwave.free_age import offset
    from .receipts import same

    c = np.array([0.1j, 0.3, -0.05j, -0.2 + 0.4j])
    for w in np.linspace(-np.pi, np.pi, 23):
        z = np.exp(-1j * w * np.arange(len(c)))
        reverse = np.exp(-1j * (2 * offset.BETA - w) * np.arange(len(c)))
        assert abs(offset.reflected(c) @ z) == pytest.approx(abs(c @ reverse))
    actual = offset.collect()
    assert same(actual, json.loads(offset.RECEIPT.read_text()))
    for report in actual.values():
        ((a, b),) = report["fixed_scale_asymmetry"]
        lo, hi = report["free_scale_asymmetry"]
        assert lo < a < 0 < b < hi
    a, b = actual["guided"]["free_scale_asymmetry"]
    assert -0.04 < a < b < 0.04

def test_next_holder_identifies_five_phases_separately():
    from .openwave.free_age import resolve
    from .receipts import same

    report = resolve.run()
    assert same(report, json.loads(resolve.RECEIPT.read_text()))
    for case, readings in report["cases"].items():
        for record in readings.values():
            assert len(record["angles"]) == 5
            for key, angle in record["angles"].items():
                assert angle == pytest.approx(1 / 16 + resolve.CONTROLS[case].get(key, 0))
            for panel in record["panels"].values():
                assert abs(panel["determinant"]) > 1e-4
                if case == "native":
                    assert panel["condition"] < 2.21
    assert report["cases"]["signed"]["double"]["angles"]["back"] == pytest.approx(0)


def test_billed_phase_compares_each_leg_before_its_turn():
    from .openwave.free_age import carrier, crossing
    from .receipts import same

    # A hold, a rejected offer, then two complete trips and cancellation.
    own = [(0, 1, 7, (0, 1)), (0, 0, 7, None), (0, 1, 7, (5, -1)),
           (4, 1, 6, None), (4, 1, 6, (5, -1)), (0, 1, 7, (0, -1)),
           (6, 1, 6, (0, -1)), (0, 1, 7, (1, 1))]
    for i, weights in enumerate([(1, 1), (1, -1), (1, 0), (0, 1)]):
        for x in (-2.3, -0.0625, 0.03125, 0.0625):
            v = np.eye(3, dtype=complex)[0]
            for j, (h, ready, q, turn) in enumerate(own):
                if ready:
                    v[0] *= carrier.STEP
                    angle = carrier.BETA
                    if j + 1 < len(own) and own[j + 1][0] != h:
                        angle += x * weights[int(h != 0)]
                    v[1:] *= np.exp(-1j * angle)
                else:
                    v[1:] *= carrier.wait(q)
                if turn:
                    v = carrier.mix(*turn) @ v
            for tag in range(3):
                a = crossing.coefficients(own, tag, [1, -1, 1, -1])[i]
                predicted = a @ np.exp(-1j * x * np.arange(len(a)))
                assert abs(predicted) == pytest.approx(abs(v[tag]), abs=1e-11)
    result = crossing.run()
    assert same(result, json.loads(crossing.RECEIPT.read_text()))
    assert result["free"]["tests"]["all"]["bands"][0][0] < -1 / 16
    assert result["guided"]["tests"]["all"]["bands"][0][0] > -1 / 32
    assert result["guided"]["tests"]["bill"]["bands"][0][0] < -1 / 16

def test_a_returned_payment_changes_the_next_approval_by_its_local_tag():
    from .openwave.free_age import next_pass
    from .receipts import same

    report = next_pass.run()
    assert same(report, json.loads(next_pass.RECEIPT.read_text()))
    for sign in (1, -1):
        for ray in (0, 1):
            via4, via6 = [report["branches"][f"{sign}/{p}"][ray] for p in (4, 6)]
            assert via4["at_0"] == pytest.approx(via6["at_0"])
            assert via4["move"][0] < via6["move"][1]
            assert via6["move"][0] < via4["move"][1]
            assert via6["move"][0] < via4["move"][0]
    sample = report["guided"]
    assert sum(map(sum, sample["ready_wait"])) == 4096
    assert sample["log_gain"] > sample["log_gain_vs_fitted"] > np.log(100)
    free = report["free"]
    assert free["refunds"] - free["lost"] == 3780
    assert free["log_gain"] > free["log_gain_vs_fitted"] > np.log(100)

def test_first_direction_bound_allows_an_early_clock_contrast():
    from .openwave import impulse

    receipt = impulse.verify()
    assert receipt["limit"] < 1.47e-7
    result = receipt["high"]
    costly, cheap = [result["to_one"][s] for s in ("1", "-1")]
    assert (costly["n"], cheap["n"]) == (2033, 2033)
    assert (costly["yes"], cheap["yes"]) == (1495, 1312)
    assert result["matched"] == 4064 and result["tail"] < 2e-10
    for depth, path in [(1, "0-1"), (2, "0-1-2"), (2, "0-1-5")]:
        row = receipt["returns"][f"1 ordinary {path}"]
        assert row["ratio"] == pytest.approx(np.exp(depth / 4))
    assert receipt["choices"]["interval"][1] < 1 / 16


def test_one_more_neighbour_sees_the_trail_at_equal_prices():
    from .openwave.impulse import further
    from .receipts import same

    seen = further.collect()
    assert same(seen, json.loads(further.RECEIPT.read_text()))
    for sign in (-1, 1):
        at_floor = seen[f"{sign}/0/0"]
        assert at_floor["like"]["free_hit"] > 0.0004
        assert at_floor["opposite"]["free_hit"] == 0
        assert seen[f"{sign}/0/1"]["like"]["free_hit"] == 0
        above = seen[f"{sign}/1/0"]
        assert above["like"]["after_at_5"] < above["opposite"]["after_at_5"]


def test_repeat_impulse_archive_from_native_offer_rates():
    from .openwave.impulse import flights

    table = flights.settings()
    assert len(set((op.kind, op.index, op.choice) for op, _ in table)) == 180
    assert tuple(flights.law.OFFER_WEIGHTS) == (0.65, 0.25, 0.10)
    flights.generate()


def test_two_questions_after_matching_the_arrival_prices():
    from .openwave.impulse import relay

    result = relay.run()
    assert [row["total"] for row in result["groups"]] == [709, 0, 881, 897]
