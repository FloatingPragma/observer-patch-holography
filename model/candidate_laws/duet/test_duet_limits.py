"""Cross-check Duet's conservation and conditional clock calculations."""

from math import exp, log10, pi

import numpy as np
import pytest

from model.candidate_laws.duet import candidate as d
from model.candidate_laws.duet.openwave import return_time
from model.candidate_laws.duet.quantum import conservation, return_filter
from model.candidate_laws.duet.quantum.instrument import Branch, event


def test_face_signal_from_charges_and_clocks():
    from .openwave.face_signal import fork, mirror, probe, rates, trail, trigger

    assert trail.verify()["structural"]["short_flow_words_after_each_release"][-1] == 0
    data = trigger.verify()
    assert data["any_tags"]["ticks"][0] > 2.33
    for receipt in data["receipts"]:
        left, right = (receipt["arms"][k] for k in ("L", "R"))
        assert left["last_two"] == right["last_two"]
        assert left["marker"] == right["marker"]
        assert left["local"]["6"] == right["local"]["15"]
        assert left["local"]["15"] == right["local"]["6"]
        assert left["local"]["6"] != left["local"]["15"]
    branches = mirror.verify()["arms"][0]["panels"]
    assert branches["C"]["mean_to_edge"][1] < branches["A"]["mean_to_edge"][0]
    predictions = rates.verify()
    p = predictions["priced"]
    assert 0.04527 < p["no_transfer"][-1] < 0.04528
    assert p["first_release_at_first_question"] < p["last_release_pays_6"]
    assert fork.verify()["timing"]["one_only_lower_each"] > 0.1495
    for result in probe.verify().values():
        angles = {k: v["relative_angle"] for k, v in result["panels"].items()}
        assert angles["+1 all"] - angles["-1 all"] == pytest.approx(5 / 9)
        assert max(abs(v) for k, v in angles.items() if "wait" in k) < 1e-11


def test_face_signal_gauss_on_observer_pairs():
    from .openwave.face_signal import archive, gauss, source

    saved = archive.verify()
    recovered = source.verify()
    assert recovered["amplitude"] == recovered["conversion"] == "1"
    assert recovered["separate_fits"] == [i for i in range(12) if i != 9]
    assert recovered["rival_second_credit"] == "9/5"
    assert (saved["count"], saved["both_known"], len(saved["without_reference"])) == (
        76,
        64,
        2,
    )
    assert saved["unchanged"]["waiting_above_threshold"] == 15385
    assert all(abs(x["before"] - x["after"]) == 5 for x in saved["paid"])
    panels = gauss.verify()["panels"]
    assert {p["transverse_times120"] for p in panels} == {128}
    for p in panels:
        assert p["terminal_times120"] == 232
        for receipt in p["receipts"]:
            assert sum(receipt["change"]) == 0
            assert sorted(map(abs, receipt["change"])) == [0] * 6 + [1] * 5 + [5]
    plus, minus = (p for p in panels if p["arm"] == "A")
    for a, b in zip(plus["observer15"], minus["observer15"], strict=True):
        assert a["readings"] == [-3, -3, 2]
        assert b["readings"] == [3, 3, -2]


def test_face_signal_silent_port_control():
    from .openwave.face_signal import outside, silent, silent_sample

    remote = outside.verify()
    for a, b in (remote[:2], remote[2:]):
        assert a["prior"] == b["prior"]
        assert a["approval"] == pytest.approx(b["approval"])
        assert a["tags"][0][0] - b["tags"][0][0] > 0.05
    data = silent.verify()
    for a, b in (data["panels"][:2], data["panels"][2:]):
        assert a["charges"] == b["charges"]
        assert a["longitudinal_times120"] == b["longitudinal_times120"]
        assert a["transverse_times120"] - b["transverse_times120"] == 240
        assert abs(a["net_credit"] - b["net_credit"]) == 4
        assert abs(a["tags"][0][0] - b["tags"][0][0]) > 0.05
    samples = silent_sample.verify()
    first = samples["first"]["panels"][0]
    p, _, _, q, _, _ = first["target"]["probabilities"]
    dist = np.array([1.0])
    n = samples["first"]["each"]
    for _ in range(n):
        dist = np.convolve(dist, [q, 1 - p - q, p])
    gap = abs(first["mean"] - (p - q))
    assert dist[abs(np.arange(-n, n + 1) / n - (p - q)) >= gap].sum() == pytest.approx(
        0.01253013
    )
    for sample in samples.values():
        a, b = sample["panels"]
        assert a["target"]["clean"] == pytest.approx(b["target"]["clean"])
        assert a["mean"] > b["mean"]


def test_quiet_partner_cancellation():
    from .openwave import quiet_partner

    data = quiet_partner.verify()
    on, off = (data["single"][key] for key in ("10", "12"))
    assert [arm["all"]["bins"]["all"]["strict"]["k"] for arm in (on, off)] == [87128, 87131]
    for name in ("all", "without_face4"):
        assert on[name]["slope"]["bounds"][1] < off[name]["slope"]["bounds"][0]
        lo, hi = on[name]["slope"]["turns_bounds"]
        assert lo < data["theory"]["hazards"]["quiet"] / 165 < hi
    assert on["wait"]["excess"] > 200 and abs(off["wait"]["excess"]) < 6
    assert (on["direction"]["plus"], on["direction"]["minus"]) == (254, 71)
    assert len(data["support"]["panels"]) == 8
    assert data["double"]["recovered"]["overlap_sq"] == .2
    for n, p in data["early"]["setting1"].items():
        assert p == pytest.approx(data["double"]["direct"][n]["cells"][3][1], abs=6e-7)
    assert data["sample"]["contrast"] > 7 * data["sample"]["standard_error"]
    resolution = data["resolution"]
    assert resolution["scalar_bound_test"] > 1.006
    assert resolution["equal_prior_success_bound"] < .50006
    assert abs(resolution["native"]["residual"]) < 1
    assert resolution["comparison"]["residual"] < -7


def test_face_clocks_observer_predictions():
    from .openwave import face_clocks

    data = face_clocks.verify()
    assert [data["domain"][k]["terminal"] for k in (16, 12)] == [440, 438]
    signs = data["counts"]["by_sign"].values()
    assert [sum(p[key]["n"] for p in signs) for key in ("near", "far", "filtered")] == [
        42314, 57749, 42021
    ]
    for panel in signs:
        assert abs(panel["original_difference"][0]) > 40
        assert max(map(abs, panel["filtered_difference"])) < 2.6
    for panel in data["forecast"].values():
        assert panel["double_6_16"]["relative"] == pytest.approx([165 / 195] * 4)
        for cohort in ("all", "ready", "wait"):
            assert panel["near"][cohort]["outcomes"][3] > 0
            assert panel["far"][cohort]["outcomes"][3] == 0
    assert data["repeat"]["first"]["extras"]["upper0"] < .001
    assert data["repeat"]["second"]["extras"]["split_p"] > .7
    detector = data["phase"]
    assert detector["inverse"]["face"] == pytest.approx(5 / 33)
    assert detector["inverse"]["competing"] == 6
    assert detector["inverse"]["angle"] == detector["inverse"]["slope"] == .0625
    assert detector["inverse"]["wait_angle"] == 0
    assert detector["controls"]["erased"]["rank"] == 3
    assert detector["controls"]["reversed"]["angle"] == -.0625
    assert detector["controls"]["wait_phase"]["wait_angle"] == .03
    assert detector["controls"]["shifted"]["contrast_mismatch"] > .0008


def test_face_clocks_local_report():
    from .openwave.face_clocks import local

    data = local.verify()
    near, far = (data[key] for key in ("near", "far"))
    assert (near["total"], far["total"]) == (14987, 16750)
    assert near["interval"][1] < far["interval"][0]
    for panel in (near, far):
        assert panel["null_p"] > .1
        for trial in panel["signs"].values():
            raw, pred = trial["observed"], trial["calculated"]
            assert 0 < len(raw["mimic"]) < len(raw["possible"]) < raw["refund"]
            assert raw["no_departure"] + len(raw["mimic"]) == raw["local"]
            assert pred["coarse"][0] < pred["no_departure"] < pred["upper"] < pred["coarse"][1]
    for sign in ("1", "-1"):
        low = far["signs"][sign]["calculated"]["coarse"][0]
        high = near["signs"][sign]["calculated"]["coarse"][1]
        assert low - high > .01046


def test_face_clocks_pair_energy_control():
    from .openwave.face_clocks import pair

    data = pair.verify()
    for row in data["paths"].values():
        work = row["work"]
        assert (work["gain"], work["debit"], work["pair"]) == (1, -1, 2)
        assert work["strict"]["after"]["electric"] == work["transfer"]["after"]["electric"]
    assert data["steps"] == [.0625, .0625]
    assert data["shifted"] == [.078125, .046875]
    assert sum(data["steps"]) == sum(data["shifted"]) == pytest.approx(data["predicted_sum"])


def test_second_visit_phase_and_price():
    from .openwave import second_visit

    result = second_visit.verify()
    for sign, answers in result["motion"]["signs"].items():
        before, after = (result["rates"][sign][str(home)] for home in (6, 0))
        assert after["p0"] / before["p0"] == pytest.approx(exp(-1 / 32))
        assert after["angle"] == before["angle"] == 0.0625
        assert after["wait"] == before["wait"] == 0
        assert after["reserve_control"] == pytest.approx(7 / 96)
        for table in answers["outcomes"].values():
            for hit, move, debit, credit in table:
                assert 0 < hit < 1
                assert debit / credit == pytest.approx(exp(1 / 16))
        _, move, debit, credit = answers["outcomes"]["0/0"][0]
        assert move > debit + 0.01
        assert debit > credit + 0.05
        assert answers["changes"]["erase"]["0/0"][1] < -0.007
    audit = result["counts"]
    assert audit["confirmation"]["observed"][-2:] == [599, 473]
    assert audit["combined"]["lower_tail"] < 0.001
    assert audit["combined"]["observed"][-2] == 728
    assert audit["combined"]["observed"][:2] == [129941, 5356]
    assert audit["combined"]["refund_tail"] == pytest.approx(0.0002373535881)
    assert audit["combined"]["first_tag_tail"] == pytest.approx(0.01001945585)


def test_second_visit_bracket_bias():
    from .openwave.second_visit import bracket

    readings = bracket.verify()
    pooled = readings["pooled"]
    assert pooled["size"] == 25929 and pooled["question_ratio"] > 1.25
    assert abs(pooled["adjusted_ratio"] - 1) < .001
    for arm in readings["arms"].values():
        for key in ("questions", "second_moment", "ready", "marks_6"):
            assert abs(arm[key]["residual"]) < 2 * arm[key]["se"]


def test_second_visit_silent_return():
    from .openwave.second_visit import silence

    receipt = silence.verify()
    assert all(receipt["pooled"]["covered"])
    fit = receipt["transfer"]["vacancy"]
    assert fit["raw"] < 0.55
    lo, hi = fit["interval95"]
    assert 0.9 < lo < 1 < hi < 1.2
    assert receipt["transfer"]["eligible"] == 28198
    assert receipt["transfer"]["survived"] == 11279


def test_second_visit_silent_control():
    # Sum every local answer on an exclusive proposal using the native
    # comparator. Test a separate lottery doubling contacts at 6 alone.
    from copy import deepcopy
    from itertools import product
    from math import prod

    from .openwave.second_visit import sample, silence, visit

    model = silence.forecast(visit.calibrate()[1])
    sim = sample.launch(-1)
    refund = event(sim, (0, 6), 0)

    def chance(state):
        rec, reads = deepcopy(state).compare(refund, Branch((0, 0)))
        assert rec["outcome"] == "odd" and rec["before"] != rec["after"]
        return prod(x["probabilities"][0] for x in reads[:2])

    mass = np.zeros(3)
    one = np.zeros(4)
    retained = asked = 0.
    kinds = (("load", 30, 2), ("face", 12, 5), ("reserve", 30, 2))
    for (kind, size, bits), weight in zip(kinds, d.OFFER_WEIGHTS, strict=True):
        p = weight / (size * bits)
        for i, bit in product(range(size), range(bits)):
            op = d.Opportunity(kind, i, bit)
            actors = sim.actors(op)
            watched = set(actors) & {0, 6}
            if not watched:
                continue
            if len(watched) == 2:
                mass[2] += p
                continue
            home = watched.pop()
            j = int(home == 0)
            mass[j] += p
            for choices in product(range(2), repeat=len(actors)):
                state = deepcopy(sim)
                rec, reads = state.compare(op, Branch(choices))
                prob = p * prod(x["probabilities"][k]
                                for x, k in zip(reads[:len(actors)], choices, strict=True))
                ready = choices[actors.index(home)] == 0
                if home == 6 and ready:
                    asked += prob
                    if rec["outcome"] != "strict":
                        retained += prob
                if rec["outcome"] != "strict":
                    one[2 * j + int(ready)] += prob * chance(state)
    shared = d.OFFER_WEIGHTS[0] / 60 * chance(sim)
    assert shared / sum(mass) == pytest.approx(model["probabilities"][0])
    one *= d.OFFER_WEIGHTS[0] / 60
    assert one / sum(mass)**2 == pytest.approx(model["one"], abs=1e-12)
    for gain in (1, 2):
        weights = mass * [gain, 1, 1]
        result = silence.reconstruct(dict(
            counts=[shared / sum(weights)],
            one=one * [gain, gain, 1, 1] / sum(weights)**2,
        ), retained / asked)
        observed = [result[k] for k in ("only_6", "only_0", "shared")]
        assert observed == pytest.approx(weights / sum(weights), abs=1e-12)
        assert result["only_6"] / result["only_0"] == pytest.approx(gain)


def test_second_visit_full_instrument_and_settlement():
    from .openwave.second_visit import echo, full, settle

    assert settle.verify() == dict(blank=210, away=11, can_cancel=221,
                                   longest_shortest=1, delivery_rounds=5)
    for independent, reference in zip(full.verify(), echo.verify()["panels"], strict=True):
        assert independent["sign"] == reference["sign"]
        for key in ("informative_per_launch", "agreement"):
            assert independent[key] == pytest.approx(reference["all_marks"][key], abs=1e-12)
        assert reference["all_marks"]["agreement_dephased"] == 0.5
        assert independent["agreement"] > 0.74


def test_three_exit_prediction_and_price_slope():
    from .openwave.collective_modes import triplet

    results = triplet.verify()
    recovered = results["cross_readout"]
    values = recovered["inferred_exit"]
    assert values["hazard"] == pytest.approx(results["panels"][0]["hazard"], abs=1e-8)
    assert sum(values["first_mark"]) == pytest.approx(values["hazard"])
    assert values["price_slope"] == pytest.approx(results["clock"]["signed_step"])
    assert recovered["refund_maximum_error"] > 0.012
    actual = results["panels"][1]["measured"][15]
    assert recovered["inferred_refund"][1]["16"] == pytest.approx(actual[5], abs=1e-8)
    assert recovered["vacancy_held_16"][1] == pytest.approx(actual[4], abs=1e-8)
    assert abs(recovered["vacancy_held_16"][2] - actual[5]) > 0.009


def test_shared_phase_needs_four_receivers():
    from .openwave.phase_control import measure

    results = measure.verify()["coincidence"]
    for mask, rate in results["iid"].items():
        excess = results["together"][mask] - rate
        flipped = results["reversed_first"][mask] - rate
        assert excess == pytest.approx(-flipped, abs=2e-15)
        if mask == "1111":
            assert excess > 8e-10
        else:
            assert abs(excess) < 2e-15


def test_clock_rates_from_anonymous_answers():
    from .openwave.five_receivers import clock

    for result in clock.verify().values():
        combined = result["challenge"]
        data = np.array(combined["real"]) + 1j * np.array(combined["imag"])
        reply = clock.read(*data)
        assert reply["p0"] == pytest.approx(exp(-7 / 16))
        assert reply["price_gap"] == pytest.approx(reply["phase_gap"])
        assert reply["phase_gap"] == pytest.approx(d.GAMMA)
        assert result["01040"] == result["04010"]
        assert result["0123401"]["price"] == 4.5
        assert result["0432121"]["price"] == 6.5
        with pytest.raises(ValueError):
            clock.read(data[0], data[1], data[0])


def test_three_rates_survive_different_reply_efficiencies():
    from .openwave.five_receivers import efficiency

    for data in efficiency.verify().values():
        assert data["gains"][0] > 1 > data["gains"][1]
        assert data["ratio"] == data["independent"]
        assert data["held"] == data["rates"]["01"]["odds"]
        for name, result in data["rates"].items():
            assert result["rows"] == (5 if name.endswith("2") else 6)
            assert result["upper"] / result["p"] == pytest.approx(data["ratio"], abs=3e-7)
            assert result["gap"] == pytest.approx(d.GAMMA)


def test_multiport_work_prediction_and_reversed_trips():
    from .openwave.five_receivers import measure

    for sign, outcome in measure.verify().items():
        routes = outcome["routes"]
        assert len(routes) == 22
        held = routes["0432104012"]
        assert held["relative"] == pytest.approx(int(sign) * 5 / 6)
        assert held["decoded"] == sum(held["bills"]) == 3
        assert min(routes["0123401"]["ready"]) > max(routes["0432121"]["ready"]) + 0.09
        a, b = routes["01040"], routes["04010"]
        assert a["angle"] == pytest.approx(b["angle"], abs=1e-11)
        assert a["decoded"] == b["decoded"] == 0
        assert max(abs(np.subtract(a["ready"], b["ready"]))) > 0.001
        assert routes["012w"]["angle"] == pytest.approx(routes["012"]["angle"])
        assert routes["012r"]["angle"] != pytest.approx(routes["012"]["angle"])
        if sign == "-1":
            assert outcome["order"]["ab"] > 10 * outcome["order"]["ba"]


def test_additive_ledger_and_native_readers():
    result = conservation.certificate()
    assert result["rows"] == 4500
    assert result["columns"] - result["rank"] == 41
    assert result["rank"] - result["like_only"] == 1
    assert result["carried"]["offers"] == 240
    assert result["carried"]["worst"] < 2e-12
    assert result["single"]["receiver_directions"] == 60
    assert result["single"]["worst"] < 2e-12
    assert result["ring"] == {"moves": 98, "largest": 5, "refusals": 2}
    assert result["operators"]["next_singular"] > 0.15
    lottery = result["lottery"]
    assert lottery["isolated"] == pytest.approx(lottery["direct"], abs=2e-12)
    assert lottery["isolated"] - lottery["raw"] > 0.003


def test_wait_sweeps_and_floor_offer():
    sim = d.ExponentialRepair(np.ones(20, int), *d.graph())
    sim.reserve2.fill(6)
    sim.energy2 = sim.total()
    sim.hands[:] = np.ones(5) / np.sqrt(5)
    wait = np.sqrt(1 - np.exp((d.SCORES - 3) / 16))
    for sweep in (1, 2, 3):
        for edge in range(len(sim.mesh.pair)):
            row, _ = sim.compare(d.Opportunity("load", edge, 0), Branch((1, 1)))
            assert row["outcome"] == "waiting" and row["before"] == row["after"]
        predicted = wait ** (6 * sweep)
        predicted /= sum(predicted)
        np.testing.assert_allclose(
            abs(sim.hands) ** 2, np.tile(predicted, (20, 1)), atol=1e-12, rtol=0
        )
    row, _ = sim.compare(event(sim, (0, 1), 0, "reserve"), Branch((0, 0)))
    assert row["outcome"] == "empty_reserve" and row["before"] == row["after"]


def test_sender_clock_against_free_refund():
    limits = return_filter.late_calls()
    assert 0 < limits["false_triplet"] < 0.001
    assert 0 < limits["false_doublet"] < 0.001
    for arm in return_time.collect()["panels"]:
        assert 1 - arm["T"]["0"]["by_tick"]["20"] >= limits["triplet_min"]
        for block, receiver in (("T", "6"), ("D", "6"), ("D", "0")):
            late = 1 - arm[block][receiver]["by_tick"]["20"]
            assert late == pytest.approx(limits["doublet"], abs=2e-12)


def test_conditional_work_against_chime_projectors():
    result = return_filter.collect()
    # Independently use Chime's Cartesian rays, with no phase fit,
    # eigensolver frame, native pulse call or transition probability table.
    normal = d.ports.N[1]
    ray = np.cross(normal, [0, 0, 1])
    rotating = d.ports.P[1, :3, :3] @ ray
    fixed = ray - rotating
    analyser = normal @ (np.eye(3) + np.expm1(1j * pi / 6) * d.ports.P[0, :3, :3])

    def work(v):
        return 0.4 / 3 + 0.6 * abs(analyser @ v) ** 2

    for key, sign in (("forward", 1), ("reverse", -1)):
        assert len(result[key]) == 25
        for n, point in enumerate(result[key]):
            expected = work(fixed + np.exp(1j * n * sign * pi / 6) * rotating)
            assert point["prior_ticks"] == n
            assert point["work0"] == pytest.approx(expected, abs=2e-12)
    assert result["ground"] == pytest.approx(work(normal), abs=2e-12)
    assert abs(result["forward"][0]["work0"] - result["forward"][6]["work0"]) > 0.02
    assert abs(result["mixed"][6] - (result["ground"] + result["mean"]) / 2) > 0.01
    ready = exp((1 + d.GAMMA - 7) / 16)
    offer = 0.65 / 60
    chance = (ready * offer / (67 / 240)) ** 12 * ready * offer / (5 / 24)
    assert result["forward"][12]["log10_per_opening"] == pytest.approx(log10(chance), abs=2e-12)

def test_free_signal_phase_and_terminal_comparisons():
    from .openwave import free_signal

    report = free_signal.verify()
    assert report["fields"] == 10 and report["rare"] == 4
    assert report["ambiguous"] == 180
    assert report["addresses"]["null_sd_units"] > 3
    assert report["late"]["phase"] == pytest.approx(5 / 18, abs=0.10)
    assert report["clean"]["probability"] > 0.00228


def test_free_signal_independent_signs():
    from .openwave.free_signal import blind

    result = blind.verify()
    assert result["addresses"]["null_tail_bound"] < 0.01
    assert abs(result["without_addresses"]["null_sd_units"]) < 3
    subset = result["delivered"]
    assert abs(subset["perpendicular"]) < 3 * subset["perpendicular_se"]


def test_free_signal_local_certificates():
    from .openwave.free_signal import delivered

    result = delivered.verify()["summary"]
    assert result["complete"] == 96 and result["misses"] == 0
    assert result["F5_different"] and result["F4_different"]
    assert result["earlier_match_before_strict"] > 0


def test_free_signal_active_and_passive_probes():
    from .openwave.free_signal import active, passive

    control = passive.verify()
    result = active.verify()
    assert control["padded_words"] * 4 == result["panels"]
    assert result["counts"]["1"]["moved"] > 0
    assert not result["counts"]["0"].get("moved")
    assert result["probability"][0] > 0.068

def test_free_signal_all_preparation_outcomes():
    from .openwave.free_signal import unselected

    comparison = unselected.verify()
    assert comparison["minimum_any_hand"] > 0.0493
    for row in comparison["panels"]:
        predicted = (2 * row["arm"] - 1) == row["t"]
        assert bool(row["counts"].get("arrived")) == predicted
        assert set(row["preparation_tags"]) > {"4"}

def test_free_signal_link_from_two_receipts():
    import json
    from collections import Counter
    from .openwave.free_signal import late

    recovered = Counter()
    for run in json.loads(late.OUT.read_text())["runs"]:
        for entry in run["seal"]["events"]:
            if "strict" not in entry:
                continue
            before, after = entry["before"], entry["after"]
            gain = after["load"][0] - before["load"][0]
            debit2 = sum(before["reserve2"]) - sum(after["reserve2"])
            assert abs(gain) == 1 and (debit2 + 2) % 4 == 0
            predicted = gain * (debit2 + 2) // 4
            assert [predicted] == before["electric"]
            recovered[predicted] += 1
    assert recovered == {-1: 2, 0: 42, 1: 4}

def test_energy_clock_antipodal_preparation():
    from .openwave.energy_clock import prepare, weigh, calibrate

    preparations = prepare.verify()["cases"]
    bills = weigh.verify()["cases"]
    assert set(bills) == set(preparations) == {"AA", "AB", "BA", "BB"}
    for name, record in bills.items():
        assert record["original_work"][name[0]] == 1
        assert record["active"][name[0]]["stored"] == 1
    assert calibrate.verify()["branches"] == 6840


def test_energy_clock_paid_reply():
    from .openwave.energy_clock import bounds, draw, echo

    theory = echo.verify()
    upper = bounds.verify()["intervals"]
    sample = draw.verify()
    assert upper["A"]["ticks"][0][1] < upper["B"]["ticks"][0][0]
    for arm, observed in sample["arms"].items():
        assert observed["chi2"] < 16
        for k, forecast in enumerate(theory["unmixed"][arm]["ticks"]):
            assert abs(observed["ticks"]["mean"][k] - forecast) < 5 * observed["ticks"]["se"][k]
        left, right = theory["all"][arm]["corrected"]
        assert left == pytest.approx(right, abs=1e-8)


def test_energy_clock_stress_and_larger_readers():
    from .openwave.energy_clock import fixed, rim, stationary

    rep = stationary.verify()
    assert rep["excess_halves"]["AB"] == rep["excess_halves"]["BA"]
    assert rep["min_slope_errors"]["direct"] == pytest.approx(np.log(3) / 2)
    assert sum(rep["paths_by_length"].values()) == 6300
    assert len(rim.verify()["regions"]) == 16
    for cut, ratio in zip(fixed.verify()["cuts"], (3, 2), strict=True):
        assert cut["readings"]["internal"]["entropy_slope"] == pytest.approx(np.log(ratio))


def test_energy_clock_fixed_landmarks_and_work():
    from .openwave.energy_clock import landmarks, profile

    flags = landmarks.verify()
    near, far = flags["raw_bounds"]
    assert near[0] - far[1] > 0.174 * flags["scale"]
    assert all(b["merges"] and b["waits"] for b in flags["blocks"])
    measured = profile.verify()
    assert measured["max_mean_steps"] == 25
    assert len(measured["equal_route_contrasts"]) == 30
    assert measured["direct_01_contrast"] == "1"
    assert measured["direct_01_irrotational"] == "19/30"
    assert measured["profile"][:3] == ["7/12", "1/4", "1/12"]


def test_frame_survey_and_transport():
    from .openwave.frames import chart, survey

    for side in survey.verify().values():
        calibration = side["inference"]
        assert len(calibration["local_axis_cosines"]) == 15
        assert calibration["smallest_singular"] > 0.20
        assert calibration["loop_traces"]["compensated"] == pytest.approx(3)
    predictions = chart.verify()
    assert predictions["charts"][1]["curvature"] == pytest.approx(0.75)
    assert predictions["transverse"]["step"] == pytest.approx(1)
    assert predictions["transverse"]["chart"] == pytest.approx(-(1 + np.sqrt(5)) / 4)
    assert predictions["max_entry_lower_bound"] > 0.0324
    assert predictions["split"] < predictions["impact"]
    assert predictions["lapse_max"] ** 2 == pytest.approx((5 + np.sqrt(5)) / 8)
    assert predictions["second"]["origins"]["0"]["excess"] > 0


def test_frame_free_prediction():
    from .openwave.frames import forecast

    scores = forecast.verify()
    assert scores["prior"]["free_partner"]["travelled"] == 2
    assert scores["opening_0"]["visited"] == list(range(20))
    assert scores["opening_0"]["travelled"] == 95
    assert scores["opening_13"]["travelled"] == 96
    assert scores["max_native_error"] < 1e-10
    check = scores["opening_0"]["scores"]["reverse_on_descent"]
    assert check["excess"] > 3 * check["conditional_sd"]


def test_frame_star_clock():
    from .openwave.frames import star

    results = star.verify()
    assert len(results["routes"]) == 16
    assert results["measured_proportions"] == [1, 1, 1, 2, 2, 2]
    assert results["euclidean_min_relative_error"] > 0.07179


def test_frame_relative_sign():
    from .openwave.frames import relative

    results = relative.verify()
    count, resolved = relative.width_check()
    assert count == 552 and resolved > 0.2
    for side in results.values():
        for table in side["upper"].values():
            r = table["routes"]
            assert abs(r["forward"]["contrast"]) > 0.3
            assert abs(r["forward"]["contrast"] - r["wait"]["contrast"]) > 0.008
        for table in side["mixed"].values():
            r = table["routes"]
            assert abs(r["forward"]["contrast"] - r["reverse"]["contrast"]) > 0.0007
    assert results["1"]["upper"]["1"]["routes"]["forward"]["plus"][4] == pytest.approx(
        0.095336, abs=1e-6
    )


def test_radar_blind_clock():
    from .openwave.radar import blind_clock, refund_gate, sector_read

    r = blind_clock.verify()
    assert (r["trials"], r["hits"], r["records"]) == (512, 425, 167838)
    assert r["table"] == [[227, 42], [45, 198]] and r["ticks"] == 122731
    assert r["lower"] > 0.821 and r["sector_max"] < 0.67
    assert r["tail"] == pytest.approx(8.59641755773e-6)
    marks = ([False] * 4 + [True] * 28) * 8
    assert blind_clock.read_clock(marks) == 1
    marks[4] = False
    assert blind_clock.read_clock(marks) == 0
    assert blind_clock.read_clock([True] + marks[1:]) == 1
    s = sector_read.verify()
    assert (s["clock"], s["work"], s["both"], s["phase"]) == (551, 620, 628, 836)
    assert s["ties"] == 1 and s["margin"] > .007
    gate = refund_gate.verify()
    assert gate["branches"] == 36 and gate["change"] == pytest.approx(.07195198636)


def test_radar_threshold_probe():
    from .openwave.radar import threshold_probe

    r = threshold_probe.verify()
    assert r["native_examples"] == 24
    assert 3228 < r["mean"][0] < r["dd"]["mean"] < r["mean"][1] < 3233
    assert 3306 < r["cap_mean"][0] < r["cap_mean"][1] < 3311
    assert r["dd"]["cdf"]["1024"] == pytest.approx(.2274127295)
    assert r["toward12"][1] < r["cap_toward12"][0] < 1/3
    assert r["work"] == pytest.approx(.5)


def test_radar_competing():
    from .openwave.radar import competing

    r = competing.verify()
    assert r["moves"] == 24
    assert r["lower"] > .001077 and r["product"] > 1.16e-6
    assert r["control"] == [2, 1, 2, 1, 1]


def test_radar_displaced():
    from .openwave.radar import displaced, hold_return

    r = displaced.verify()
    assert (r["trials"], r["hits"], r["records"]) == (1024, 836, 314304)
    assert (r["contacts"], r["timeouts"], r["questions"]) == (1021, 0, 18269)
    assert r["tail"] == pytest.approx(2.44448290584e-7, abs=1e-15)
    assert r["lower"] > r["initial"] > .765 and r["scrambled_max"] < .585
    assert displaced.local_guess([(3, 4)]) == 1
    assert displaced.local_guess([(17, 4)]) == displaced.local_guess([(3, 0)]) == 0
    assert displaced.local_guess([(None, None)] * displaced.LIMIT) == 0
    with pytest.raises(AssertionError):
        displaced.local_guess([(None, None)])
    h = hold_return.verify()
    assert (h["tagged"], h["misses"], h["direct"]) == (508, 30, 357)
    assert h["by_holds"][1] == [0, 83] and h["direct_misses"] == 12


def test_radar_two_bits():
    from .openwave.radar import two_bits

    r = two_bits.verify()
    assert (r["trials"], r["hits"], r["records"]) == (512, 417, 55388)
    assert r["tail"] == pytest.approx(0.00031803403754)
    assert r["predicted"] == pytest.approx(0.8386193145)
    assert r["follow"] == dict(trials=32, raw=26, clock=21, slow=6)
    assert r["balanced"]["settings"] == 21
    assert r["balanced"]["min_T"] > 0.05 and r["balanced"]["symbols"] == 7


def test_radar_unused_ticks():
    from .openwave.radar import unused_ticks

    r = unused_ticks.verify()
    assert (r["selected"], r["transfers"], r["distance"]) == (22, 55, 3)
    assert [i for i, t in enumerate(r["rows"]) if t is None] == [8, 11, 18, 20]
    assert r["rows"][25]["route"] == (17, 7, 16, 11, 10, 11, 12, 17)
    assert [(t["local"], t["relay"]) for t in r["scores"]] == [
        (40, 56), (38, 55), (65, 56), (63, 56)
    ]
    held = r["scores"][3]
    assert held["p"] == pytest.approx(0.704695822)
    assert held["gain95"] == [0.748, 1.592] and held["double_p"] < 0.002
    control = r["control"]
    assert control["equal_p"] < 0.001 and control["double_p"] > 0.46
    assert control["gain95"] == [1.248, 2.469]


def test_radar_outside_order():
    from .openwave.radar import outside_order

    r = outside_order.verify()
    five = r["tests"]["5"]
    assert five["archive_hits"] == [2, 2] and five["copies"] == 3000
    assert five["grouped_upper"] < .038 < .055 < five["interchanged_lower"]
    assert max(five["errors"]) < .01


def test_radar_flight_legs():
    from .openwave.radar import flight_legs

    r = flight_legs.verify()
    assert [r[k] for k in ("transfers", "returns", "triples", "excluded", "farther")] == [475, 103, 16, 6, 2]
    assert r["best"]["ready"] == [58, 73, 23, 26]
    assert r["best"]["questions"] == [60, 77, 23, 26]
    for name in ("extension", "paid"):
        assert r[name]["sender"] == 1 and r[name]["remote"] == 17
        assert r[name]["block"] == 47 and r[name]["log10_floor"] > -144


def test_radar_settled_words():
    from .openwave.radar import settled_words

    r = settled_words.verify()
    assert r["patterns"] == 8 and r["placements"] == 8855
    assert r["face_counts"] == [3060, 680, 120, 15, 1]
    assert r["local_ranks"] == [8, 3]


def test_radar_far_face():
    from .openwave.radar import far_face

    r = far_face.verify()
    assert r["archive"]["3"] == [663, 133, 24, 9, 0]
    assert max(r["error"], r["single_price_error"]) < 1 / 4096
    for site in r["sites"].values():
        assert site["stationary"][0][0] > .165 > .162 > site["stationary"][1][1]
        assert site["min_gap"] > .0036 and len(site["twice_threshold"]) == 20
        assert site["weighted"][0] > .1683 > .16814 > site["weighted"][1]


def test_radar_far_ports():
    from .openwave.radar import far_ports

    r = far_ports.verify()
    assert r["error"] < 1 / 4096
    for home in ("12", "13"):
        ports = r["receivers"][home]
        assert ports["gap"] > 4.9e-7 and len(ports["intervals"]) == 8


def test_radar_far_order():
    from .openwave.radar import far_order

    r = far_order.verify()
    assert 4.94e-16 < float(r["native"]["odd"][0]) < 4.96e-16
    assert float(r["reflected"]["odd"][0]) < -4.94e-16
    assert all(float(x) == 0 for x in r["real"]["odd"])


def test_radar_matched_order():
    from .openwave.radar import matched_order

    r = matched_order.verify()
    assert r["weights"][2] == pytest.approx(4.296135534e-11, abs=1e-19)
    assert 0 < r["weights"][26] < 4e-49
    assert all(max(v) < .01 for v in r["errors"].values())
    for arm in r["arms"].values():
        assert arm["AB"]["zero"] < 1e-35 < .011 < arm["BA"]["zero"]
        assert arm["half"]["first"] < .803 < .824 < arm["long"]["first"]
        assert arm["half"]["ticks"] > 1.22 > arm["long"]["ticks"]


def test_radar_order_clock():
    from .openwave.radar import order_clock

    r = order_clock.verify()
    assert r["records"] == 31343 and r["counts"] == [0, 3]
    assert max(r["error"]) < .01 and len(r["clocks"]) == 26
    assert r["faces"] == [[12, 13], [12, 13]]


def test_radar_whole_pair():
    from .openwave.radar import floor_pair

    result = floor_pair.verify()
    assert result["pre_counts"] == [1, 6, 18] and result["meetings"] == 5
    assert result["routes"] == 20 and result["detour_lower"] > 0.04213
    assert result["placements"] == 8855 and result["whole_face"] == 70
    assert result["two_receivers"] == 10 and result["eleven_twelve"] == 1


def test_radar_emission_angles():
    from .openwave.radar import emission

    d = emission.verify()
    assert d["opposite"] == .5 and d["weighted"] == [[.25,.25],[.25,.25]]
    assert d["directions"]["surface"]["cosines"][0][1] == pytest.approx(-1)
    assert d["directions"]["rim"]["cosines"][0][1] > -.85
    assert d["fresh"]["4"]["both_paid"][0][0] > d["fresh"]["0"]["both_paid"][0][0]
    assert d["control"]["releases"] == 365


def test_radar_passive_pair_bound():
    from .openwave.radar import signal_bound

    info = signal_bound.verify()
    assert info["detour"]["blind_tv"] == pytest.approx(1 / 320)
    assert info["prepared"]["trail_tv"] == pytest.approx(3 / 16)
    assert info["joint"]["blind_success"] < .558 < info["joint"]["signed_success"]
    assert info["success_loss"] < .000778


def test_radar_payment_clock():
    from .openwave.radar import timed_pair, timing_bound

    data = timed_pair.verify()
    assert data["prefix"]["probability"] == pytest.approx(.000184047305)
    for key, lo in (("first",.00168),("ticks",.00285),("count",.00292),("race",.000055)):
        assert data["results"][key]["delta"] > lo
    assert timing_bound.verify() == {"race": 1, "first": 210, "count": 210, "ticks": 210}


def test_radar_neutral_moments():
    from .openwave.radar import payment_rank, payment_reader

    rank = payment_rank.verify()
    result = payment_reader.verify()
    assert rank["rank"] == 15 and rank["without_extra"] == 14
    assert result["error"] < 1e-9 and 35058 < result["gains"] < rank["gain_bound"]
    assert result["quiet"] == pytest.approx(.77284327)
    assert all(abs(a[0]-b[0]) > .00004 for a,b in zip(result["held"],result["shuffled"],strict=True))


def test_radar_free_input_fit():
    from .openwave.radar import free_inputs

    result = free_inputs.verify()
    assert result["max_error"] > .5 and result["max_contrast"] > 1
    assert result["scores"]["product"][2] < .92 < result["scores"]["linear"][2]
    assert max(result["bias"]) < 1e-5
    assert max(x["gain"] for x in result["late"]) < 2.6


def test_radar_late_free():
    from .openwave.radar import late_free

    data = late_free.verify()
    assert data["count"] == 192 and data["nonzero"] == 181
    assert data["separated"] == 142 and data["lower"] > .00303
    assert all(max(x) - min(x) <= 1+1e-12 for x in data["scores"])


def test_radar_late_opposition():
    from .openwave.radar import after_pair

    data = after_pair.verify()
    assert data["address"] == "1/13125" and data["error"] < .0004
    opp, shared = [data["arms"][case] for case in ("opposite", "common")]
    assert opp["late"]["different"] - shared["late"]["different"] > .115
    assert opp["paid"]["different"] - shared["paid"]["different"] > .0006
    response = data["by_sign"]
    assert response["(1, -1)"]["corrected"] > .731
    assert response["(-1, -1)"]["corrected"] < .281


def test_radar_free_conjugate_readings():
    from .openwave.radar import conjugate_check, conjugates

    earlier = conjugates.verify()
    assert [v["correct"] for v in earlier] == [63, 34]
    fresh = conjugate_check.verify()
    assert fresh["pairs"] == 192 and fresh["successes"] == [69, 59]
    assert fresh["moves"] == 5625 and fresh["holds"] == 5582
    assert 204 < fresh["factor"] < 205 and fresh["ties"] == 0


def test_radar_joint_sign():
    from .openwave.radar import joint_sign

    result = joint_sign.verify()
    assert result["different"][0][1] == pytest.approx(0.73145374)
    assert result["different"][1][1] < 0.281
    assert 0.5 < result["independent_upper"] < 0.502
    assert result["minimum_opposite_at_one_percent"] > 0.977


def test_radar_random_kick():
    from .openwave.radar import kick

    panels = kick.verify()
    for name, stopped in (("pooled", 61), ("new", 93)):
        rows = panels[name]["horizons"]
        assert rows["64"]["cancelled"] == stopped
        assert rows["4"]["response"] > rows["16"]["response"] > rows["64"]["response"]
        for k in ("4", "16", "64"):
            assert abs(rows[k]["residual"]) < rows[k]["residual_bound"]


def test_radar_orientation_from_free_pairs():
    from .openwave.radar import registration, tetrahedron

    face = tetrahedron.verify()
    data = registration.verify()
    assert data["minority"] == face["tetrahedron"] == [4, 9, 12, 15]
    assert data["next"]["best_gap"] > 13 and data["mirror_gap"] > 24
    assert data["blind"]["choices"] == 6 and data["blind"]["nearest"] == 15
    assert data["blind"]["held"]["min_log_ratio"] > 9
    assert data["ticks"] == [22350, 9209] and data["questions"] == [28389, 11735]
    assert [v["edge"] for v in data["better"]] == [[9, 18], [14, 19]]
    assert [data["compass"][str(k)] for k in (1, 4, 6)] == pytest.approx([-8/9, 8/9, 0])


def test_radar_independent_turns():
    from .openwave.radar import incidences

    result = incidences.verify()
    assert result["assigned"] == 60 and result["held"] == 20
    assert result["detectable"] == 17
    assert result["minimum_gap"] > .0308 and result["per_panel"] == 20873
    assert all(record["max_shift"] > .25 for record in result["controls"])


def test_radar_turn_and_direction():
    from .openwave.radar import directions, vector

    exposure = directions.verify()
    assert len(exposure["routes"]) == 6
    for row in exposure["panels"].values():
        assert max(map(abs, row["dots"])) - min(map(abs, row["dots"])) > .07
    charge = exposure["panels"]["-1"]
    assert charge["selected"][1] > 1/3 > charge["opposite"][1]
    phases = vector.verify()
    assert phases["native_sum"] == pytest.approx(2 * phases["calibrated"])
    assert abs(phases["vector_sum"]) < 1e-11 and phases["angle_error"] < .087


def test_radar_clock_coincidence():
    from .openwave.radar import coincidence

    data = coincidence.verify()
    assert data["error"] < 1e-11 and .0103 < data["radius"] < .0104
    assert .52326 < data["short_angle"] < .52327 and data["control"] > .16
    assert all(.00305 < p < .00306 for _, _, p in data["short"])
    assert len(data["readings"]) == 13
    assert .00000028 < max(r["rate"] for r in data["readings"]) < .00000029
    assert 6e-14 < min(r["rate"] for r in data["readings"]) < 6.1e-14


def test_radar_reversible_limit():
    from .openwave.radar import cycle, restore

    witness = restore.verify()
    assert witness["completion"] == {"turns": 60, "half_turns": 15, "ordered_pairs": 30}
    a, b = witness["banks"]
    assert a["log_gain"] < 0 < b["log_gain"]
    assert a["min_radius"] > 10 and b["min_radius"] > 14
    assert [r["words"] for r in (a, b)] == [123, 120]
    assert [r["phase_zero"] for r in witness["native"]] == pytest.approx(
        [.07141706, .16295838], abs=1e-8
    )
    bound = cycle.verify()
    assert bound["counts"][-1] == 93750
    assert .05816 < bound["eta"] < .05818 and bound["bound"] < .992


def test_radar_charge_split():
    from .openwave.radar import split

    s = split.verify()
    assert .50825 < s["contrast"] < .50827
    assert s["worst_axis_three"] > .72 and abs(s["compensated_contrast"]) < 1e-12
    assert s["double"][0] > s["double"][1] and s["vacancy"][0] < s["vacancy"][1]


def test_radar_rotation_sign():
    from .openwave.radar import interference, retraces

    mobile = retraces.verify()["panels"]
    for a, b in (interference.verify()["panels"], mobile[:2]):
        assert a["lift"] < -.99999 and b["lift"] > .99999
        assert max(a["angle_error"], b["angle_error"]) < .004
        assert abs(complex(*a["ba"]) / complex(*a["ab"]) + 1) < .002
        assert abs(complex(*b["ba"]) / complex(*b["ab"]) - 1) < .004
    a, b, hold, _ = mobile
    assert a["trips"] == 25 and b["trips"] == 50 and hold["residual"] < 1e-12
    assert 2.76e-5 < b["residual"] < 2.77e-5
    for key in ("fixed", "cyclic"):
        assert abs(complex(*b[key][1]) / complex(*b[key][0]) - complex(*b["quotient"])) < 1e-10


def test_radar_separation_and_recombination():
    from .openwave.radar import pair_lock

    result = pair_lock.verify()
    assert result["words"] == 32
    assert result["paired"]["completed"] == 3
    assert result["separated"]["probes"]["1"] == [2, [True, False, False]]
    assert 0 < result["pooled"]["upper"] < .25
    p = result["pooled"]["table"]
    assert p["whole"]["hi"] < p["half"]["lo"]
    assert abs(p["pooled"]["rate"] - p["whole"]["rate"]) < 1e-14
    assert result["quadratic"]["completed"] == 0
    for case in result["branches"]:
        for record in case["records"]:
            assert sum(record["terminal"]) == -2
            assert sorted(record["shares"]) == [0, 1]


def test_radar_forward_signs():
    from .openwave.radar import forward

    data = forward.verify()
    assert -1.2e-11 < data["prediction"]["move_gap"] < -1.1e-11
    for sign in ("double", "vacancy"):
        assert abs(data["blank"][sign]["move"] - data["blank"][sign]["hold"]) < 1e-17


def test_radar_oblique_refund():
    from .openwave.radar import gradient_echo

    data = gradient_echo.verify()
    assert (data["held"], data["short_held"]) == (480, 12)
    for row in data["rows"].values():
        assert row["1"]["slope"] == 0
        assert row["4"]["slope"] > .002 and row["6"]["slope"] > .002


def test_radar_clock_reward():
    from .openwave.radar import reward

    result = reward.verify()
    assert result["loop_work"] == 0 and result["loop_gain"] > .88
    assert result["funding_checks"] == 34 and result["payer_gain"] < 0
    assert result["equal_price_bills"] == {"odd": 1, "strict": -1}


def test_radar_local_energy_split():
    from .openwave.radar import partition

    readings = partition.verify()
    assert readings["allocations"] == 3**20
    assert readings["dimension"] == 20 and readings["even_dimension"] == 1
    assert readings["wrong_edges"] == 6 and readings["moved_halves"] == 60
    assert readings["error"] < .06


def test_radar_clock_at_cancellation():
    from .openwave.radar import polarity, sharp

    launch = polarity.verify()
    for reading, beat in zip(launch, sharp.verify(launch), strict=True):
        ground, excited = reading["panels"]
        assert abs(ground["phase"] - excited["phase"] - beat["frequency"]) < 1e-10
        assert abs(beat["frequency"] - reading["gain"]) < 1e-10
        assert 0 < beat["question"] < beat["frequency"]
        assert beat["age"][0][1] * beat["age"][50][1] < 0
        assert abs(beat["hold"][1]) < 1e-12
        assert 0 < beat["late"] < 1e-33


def test_radar_pair_orientation():
    from .openwave.radar import pair_phase

    rows = pair_phase.verify()["rows"]
    assert len(rows) == 4
    for row in rows:
        assert row["native"]["witness"] > 0 > row["odd"]["witness"]
        assert abs(row["erased"]["witness"]) < 1e-24


def test_radar_log_range():
    from .openwave.radar import attenuation

    result = attenuation.verify()
    assert result["lower_bound"] == "3/2"
    assert result["held_upper"] == "1/18"
    assert result["offset_witness"]["offset"] > 0


def test_radar_neutral_scale():
    from .openwave.radar import concave, erasure, neutral

    price = neutral.verify()
    assert abs(price["exponent"] - 2) < 1e-12
    assert price["third"][1] - price["rival"] > .029
    test = erasure.verify()
    assert test["control"]["intact_halves"] == "1/2"
    for case in test["cases"]:
        assert case["neutral"]["bias"] > .06
        assert abs(case["weak"]) < 1e-12
    assert all(r["upper"] < .25 for r in test["resolution"])
    radial = concave.verify()
    assert radial["mean"]["slopes"] == ["20"] * 4
    assert radial["fitted"]["strength"] == ["1"] * 4


def test_radar_relative_charge():
    from .openwave.radar import relative

    double, vacancy = relative.verify()
    assert 1.648 < double["D"] < 1.649
    assert abs(double["D"] * vacancy["D"] - 1) < 1e-12
    for row in (double, vacancy):
        assert abs(row["estimated"] - row["sign"]) < 1e-12
        assert abs(row["one_lap"]["D"] ** 2 - row["D"]) < 1e-12
        assert row["mixture"]["alternative"] > 1.0029
        assert row["sample"]["lower"] > 0.5 or row["sample"]["upper"] < -0.5


def test_radar_odd_bill():
    from .openwave.radar import bill, bill_archive

    result = bill.verify()
    assert result["width"] < 1 < result["changed"]
    assert 0 < result["sharp"][0] < .021 and 1.979 < result["sharp"][1] < 2
    assert len(result["cases"]) == 8
    for panel in result["cases"]:
        assert panel["observed"] == panel["predicted"]
        if panel["probe"] == 1:
            assert panel["compatible"] == [panel["observed"]]
    archive = bill_archive.verify()
    assert all(len(r["candidates"]) > 1 for r in archive["free_age"])
    assert all(len(r["upper_candidates"]) > 1 for r in archive["flight"])


def test_radar_transit():
    from .openwave.radar import transit

    result = transit.verify()
    assert result["held"] == 1296
    legs = [step for r in result["cases"] for step in r["crossings"]]
    assert len(legs) == 26
    assert sum(c["cost"] < 0 for c in legs) == 6
    assert max(c["max_departure"] for c in legs) > .004


def test_radar_through():
    from .openwave.radar import admission, through

    for row in through.verify().values():
        assert len(row["held"]) == 4 and abs(row["mixed"]) > 7e-8
        assert len(row["readings"]) == 48
    turns = admission.verify()
    assert turns["4"]["repeat_minus_reverse_cost"] > .00057
    assert abs(turns["1"]["repeat_minus_reverse_cost"]) < 1e-13


def test_radar_first_separation():
    from .openwave.radar import front, offset

    rows = front.verify()["rows"]
    assert [r["ticks"] for r in rows] == [2, 4, 6, 8, 10]
    assert all(r["ticks"] == 2 * (1 + r["work"]) for r in rows)
    near, other, far = offset.verify()["rows"]
    assert near["ticks"] == other["ticks"] < far["ticks"]
    assert near["minimum_work"] < other["minimum_work"] == far["minimum_work"]


def test_radar_visit_price():
    from .openwave.radar import spending

    report = spending.verify()
    assert report["calibration"]["gap"] == pytest.approx(1)
    for case in report["visits"].values():
        assert float(case["paid"]) - float(case["blocked"]) > 0.026
    assert report["precision"]["minimum"] > 4 * report["precision"]["error"]


def test_radar_repeated_payments():
    from .openwave.radar import memory, one_tick

    result = memory.verify()
    a, b = (result["held"][word] for word in ("252", "522"))
    assert float(b["observed"]) - float(a["observed"]) > 2.125e-5
    assert float(result["quadratic"]) < 0 < float(result["zero_phase"])
    assert len(result["inputs"]) == 100
    clock = one_tick.verify()
    assert len(clock["short"]["inputs"]) == 12
    assert float(clock["angle"]) == float(clock["short"]["step"]) == 0.0625
    assert clock["measured"] == clock["forecast"]
    assert float(clock["zero"]) - float(clock["measured"]) > 0.0036


def test_radar_remote_clock():
    from .openwave.radar import locate, reciprocal

    report = reciprocal.verify()
    atlas = report["location"]["templates"]
    assert report["port_maps"]["2_15"] == [6, 1, 4]
    assert len(atlas) == 16
    assert report["location"]["tick_gap"] > 0.35357
    for key, case in report["certified"].items():
        selected, margin = locate.decode(case["locator"]["same"], atlas)
        assert selected == key and margin > 0.00005914
        if "direction" in case:
            lo, hi = map(float, case["direction"])
            assert hi < 0 if key in ("2", "9") else lo > 0
            assert float(case["memory"][1]) < 0
    with pytest.raises(ValueError):
        locate.decode(["19/30"] * 3, atlas)
    moments = report["moments"]["2"]
    ports = np.array(moments["ready"][0])
    assert 1.35e-6 < moments["scaled_visits"][0][0] - (ports @ ports)[0, 0] < 1.36e-6


def test_radar_return_ports():
    from .openwave.radar import cone, endpoint

    clocks = endpoint.verify()
    assert len(clocks["rows"]) == len(clocks["near"]) == 512
    assert sum(row[-2] for row in clocks["rows"]) == 291702
    result = cone.verify(clocks)
    assert result["static"]["per_launch"] == ["71/210", "34/105"]
    assert result["archive"]["near"]["rows"] == [[76, 46, 1], [58, 18, 0], [62, 28, 0]]
    assert result["archive"]["far"]["opposite"] == 55
    assert result["archive"]["near"]["null_tail"] < 0.002
    for key in ("ready", "questions"):
        table = result["tests"][key]["5"]
        assert 1e-17 < table["1"]["contrast"] < 2e-17
        assert table["all"]["contrast"] == pytest.approx(1 / 70)
        for row in table.values():
            assert np.ptp(row["all_ports"]) < 2e-12 * max(row["all_ports"])


def test_radar_forced_contacts():
    from .openwave.radar import bridge, forced

    result = forced.verify()
    assert result["first_full_closure"] == 841
    assert result["edges_one_report_earlier"] == 27
    assert result["forced_per_1024"].count(30) == 7
    assert result["rival_first_failure"] == 137
    with pytest.raises(ValueError):
        forced.force([(i, {5, i}) for i in range(4)])
    predictions = bridge.verify()
    assert predictions["witness_count"] == predictions["matched_bills"] == 30
    assert predictions["single_write"] == ["19/30", "1"]


def test_radar_joint_visits():
    from .openwave.radar import visits

    result = visits.verify()
    assert result["weighted"]["directions"]["antipodes"] == 20
    assert result["weighted"]["work_rms"] < 0.011
    for key in ("weighted", "raw", "first", "last"):
        panel = result[key]
        assert panel["strongest_other"] < 0.5 < panel["weakest_edge"]
        assert panel["directions"]["modes"] == 3
    assert result["independent"]["work_rms"] > 0.24
    assert result["independent"]["correct"] == 0


def test_radar_paired_delay():
    from .openwave.radar import paired

    result = paired.verify()
    pooled = result["pooled"]
    assert result["prior"]["two_sided"] < 0.001
    assert pooled["questions"]["two_sided"] > 0.3
    assert pooled["additional"]["maximum"] == 894
    assert pooled["additional"]["at"] >= 0.01 > pooled["additional"]["next"]
    assert pooled["control"]["excess_per_payment"] > 0.86


def test_radar_return_response():
    from .openwave.radar import response

    result = response.verify()
    assert result["count"] == 512 and result["stays"] == 10116
    assert result["given_stays"] > 86 and result["emitter_only"] > 26
    assert result["zeros"][0] == 9
    assert result["spatial"]["raw_transition"][-1] < -0.02
    assert result["recovered"]["hit"][-1] == "1/43"


def test_radar_pair_width():
    from .openwave.radar import width

    result = width.verify()
    rows = result["cases"]
    assert [r["marks"] for r in rows] == [76, 25, 0, 0, 0]
    assert rows[0]["K"] < 0.75 < rows[1]["K"]
    assert [r["K"] for r in rows[2:]] == [1, 1, None]
    assert result["controls"][-1]["K"] == 1


def test_radar_motion_clocks():
    from .openwave.radar import volume

    result = volume.verify()
    assert result["max_changed_probability"] > 0.014
    cases = result["cases"]
    for row in cases.values():
        assert row["predicted"] == pytest.approx(row["load_clock"], abs=2e-12, rel=0)
    a = cases["AA"]
    assert a["volume"] == pytest.approx(cases["AA+"]["volume"])
    assert a["load_clock"] == pytest.approx(cases["BA"]["load_clock"])
    assert a["load_clock"][5] == pytest.approx(a["load_clock"][13])
    assert a["paid"][5] < a["paid"][13]
    assert a["volume"][5] > a["volume"][13]


def test_radar_motion_phase():
    from .openwave.radar import phase

    result = phase.verify()
    assert result["return_test"]["excess"] > 0.0042
    cases = result["cases"]
    a, b = cases["perpendicular+"], cases["perpendicular-"]
    assert a["direct"] == pytest.approx(b["direct"])
    assert a["first_edge"][0] == pytest.approx(b["first_edge"][0])
    assert a["hold"] == pytest.approx(b["hold"])
    assert b["observed"][0] - a["observed"][0] > 0.006
    for row in cases.values():
        assert row["forecast"] == pytest.approx(row["observed"], abs=2e-12, rel=0)


def test_radar_second_transfer():
    from .openwave.radar import race

    result = race.verify()
    assert result["matched_controls"] == 8 and result["blocked_arms"] == 4
    for case in result["cases"]:
        assert case["arms"]["0"]["funded"]
        for j in ("2", "5"):
            arm = case["arms"][j]
            if case["h"] == 6:
                assert arm["R"] == arm["R_ready"] == 0
                assert arm["p1"] is None
            else:
                assert arm["R_ready"] > arm["R"] > 0
                assert arm["p1"] == pytest.approx(case["arms"]["0"]["p1"])


def test_radar_return_work():
    from .openwave.radar import power

    result = power.verify()
    assert len(result["cases"]) == 32
    assert result["z"] == pytest.approx(result["blank_z"])
    for name, work in (("blank", 0), ("written", 1), ("loop_1", 1), ("loop_2", 4)):
        row = result["mixtures"][name]
        assert len(row["events"]) == 15
        assert row["work"] == pytest.approx(work, abs=1e-10)
        assert abs(row["residual"]) < 2e-15
    for row in result["comparisons"]:
        if row["prior"] == "blind":
            assert row["signed_joint"] == pytest.approx(row["blank_joint"])
            assert row["signals"][0] - row["signals"][1] > 0.0019
    assert result["split"]["apparent_work"] == pytest.approx(0.25)
    assert result["split"]["residual"] > 7e-8


def test_radar_echo_phase():
    from .openwave.radar import echo_phase

    result = echo_phase.verify()
    assert result["held"] == 16 and result["max_selective_error"] > 0.24
    for row in result["data"].values():
        assert row["prediction"] == pytest.approx(row["contrast"], abs=3e-12)
    assert result["data"]["48_2_-1_1"]["contrast"] < 0
    assert result["data"]["48_1_-1_1"]["contrast"] > 0
    assert result["controls"]["4"]["contrast"] == pytest.approx(0)


def test_flight_free():
    from .openwave.flight import read

    result = read.verify()
    assert result["releases"] == 128
    assert result["travelled"] == 127
    assert result["detectors"] == list(range(20))
    assert result["max_probability_error"] < 2e-12
    assert result["matched"]["ticks"]["minimum_error"] > 0.08
    assert result["free"]["controls"]["final_only"]["gain_lower"] > 2.9
    assert result["omit_29"]["gain_lower"] < 0.01


def test_flight_receipts():
    from .openwave.flight import balance, order, residue

    final = residue.verify()
    assert final["stable_count"] == 6 and final["settled_work"] == balance.FLOOR
    result = balance.verify()
    assert result["label_hits"] == 128
    assert result["totals"] == {"past": 699, "unordered": 0, "future": 265}
    assert result["sample_hits"] == {
        "sample_max_error_hit": 2,
        "sample_likelihood_hit": 6,
    }
    assert result["examples"]["34"]["from_labels"] == 10
    assert sum(result["paths"].values()) == 128
    control = order.verify()
    assert control["groups"] == {"past": 0, "unordered": 5, "future": 0}
    assert control["early"]["E"] + 5 == control["late"]["E"]


def test_flight_matched():
    from .openwave.flight import bills, matched, outgoing

    phases = matched.verify()
    assert phases["matched_pairs"] == 24
    assert phases["max_pooled_difference"] < 3e-12
    assert bills.verify()["indices"] == 1004
    release = outgoing.verify()
    for mode in ("forward", "reverse"):
        assert release["closures"][mode]["orders"] == 19
    for row in release["panels"]:
        assert row["release"] == (20 if sum(row["turns"]) else 0)


def test_flight_triggers():
    from .openwave.flight import trigger, trigger_records

    census = trigger.verify()
    assert census["stable_count"] == sum(census["witness_moves"].values()) == 270
    assert census["trigger_count"] == 12
    for row in census["census"]:
        assert row["released"] == int(row["same_distance"] and row["change"] == 1)
    assert census["near"]["paid"] == 1
    archive = trigger_records.verify()
    assert archive["stable"] == 51
    assert archive["triggers"] == [21, 33, 45, 101, 111]
    assert archive["stable_paid"] == 5 and archive["active_paid"] == 260
    assert archive["without_strict"] == [207, 228]


def test_flight_polarization():
    from .openwave.flight import polarization

    trial = polarization.verify()
    assert trial["exposure"] == pytest.approx(1 / 18)
    assert trial["cases"]["oblique"]["inferred"] == pytest.approx([0, 0.6, 0.8])
    assert trial["face_ratio"] == pytest.approx(1)
    assert trial["control_share"] > 0.54
    for panel in trial["cases"].values():
        assert panel["predicted"] == pytest.approx(panel["held"], abs=2e-12)


def test_flight_payment_map():
    from .openwave.flight import compass

    result = compass.verify()
    assert result["tested"] == 49 and result["errors"] == 0
    assert result["records"]["payments"] == 38 and result["contacts"] == 30
    assert result["refund_only"] == 25 and result["distance_only"] == 3
    assert {s for s, n in result["origin_errors"].items() if not n} == {"0", "13"}


def test_flight_retry():
    from .openwave.flight import funded, retry

    data = retry.collect()
    assert data["trials"] == 96 and data["minimum_ready_pair"] > 0.84
    assert data["waits_tested"] == 2016 and data["checks"] == 672
    assert data["uncalibrated_tag4"] < 0.94
    rng = np.random.default_rng(202612220527)
    for panel in funded.PANELS:
        sim, records = retry.run(funded.HANDS["oblique"], panel, 8, rng)
        assert np.all(sim.load == 1)
        assert np.array_equal(sim.reserve2, funded.prices(8))
        assert len(records) >= 6 + panel.count("1")


def test_flight_race():
    from .openwave.flight import certificate, decode, race

    data = race.verify()
    p = data["probabilities"]
    assert p["winner"]["None"]["tag03"] - 0.5 > 2.57e-10
    assert p["winner"]["4"]["tag03"] < p["winner"]["4"]["upper"]
    assert p["winner"]["8"]["tag03"] > p["winner"]["8"]["upper"]
    assert abs(p["without_turns"]["None"]["tag03"] - 0.5) < 2e-13
    result = decode.verify(data=data)
    assert result["results"]["oblique"]["vector"] == pytest.approx([0, 0.6, 0.8])
    assert result["plus_minus"][1] > 0.0005
    assert result["singular"][-1] > 0.00027
    # Mutating an unreachable-at-launch allocation still fails the global test.
    points, v = race.solve(2, "winner")
    v[points.index((19, 19)), 9] += 1e-9
    with pytest.raises(AssertionError):
        certificate.check(points, v, "winner", False)
