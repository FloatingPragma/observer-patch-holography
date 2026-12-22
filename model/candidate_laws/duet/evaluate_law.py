"""Score the Duet candidate with the shared evaluation checks."""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

from model.evaluation import evaluate as ev
from model.evaluation.scorecard import section as oph_section

from . import candidate as cand
from .openwave import flight as travelling
from .geometry import ball, clock as spatial_clock, source as regional_source
from .openwave.collective_modes import triplet
from .openwave.phase_control import measure as shared_launch
from .openwave.five_receivers import measure as five_receivers
from .openwave import (
    additive_work,
    arrival_forecast,
    backreaction,
    binding,
    bridge_field,
    carried_current,
    central,
    charge_unit,
    circuit_clock,
    circuit_memory,
    circuit_return,
    circulation,
    clock_control,
    clock_limit,
    clock_phase,
    coherent_transfer,
    copy_work,
    current,
    cut,
    cut_current,
    delayed_choice,
    distant_clock,
    electric_identity,
    cycle,
    cycle_sample,
    deflection,
    dipole,
    dispersion,
    dual_clock,
    encounter,
    equal_range,
    field,
    final_work,
    first_light,
    holder_rate,
    split_exit,
    settled,
    calorimeter,
    free_age,
    velocity,
    echo,
    second_visit,
    face_clocks,
    face_signal,
    free_signal,
    energy_clock,
    frames,
    radar,
    remote_time,
    quiet_partner,
    impulse,
    writer,
    first_return,
    flight_likelihood,
    four_phases,
    free_invariants,
    free_phase,
    free_probe,
    green,
    histories,
    home_phase,
    joint_phase,
    late_pair,
    listeners,
    locator,
    loop,
    many_signs,
    meeting,
    moving_dial,
    outgoing,
    outside_tick,
    outside_work,
    paid_clocks,
    paid_decay,
    paid_incoming,
    paid_launch,
    paid_relay,
    paid_strict,
    pair_energy,
    paired_exits,
    phase,
    plateau_wave,
    polarization,
    polarized_release,
    quiet_arms,
    quiet_decay,
    quiet_echo,
    quiet_probe,
    quiet_rank,
    quiet_wave,
    range_test,
    real_transfer,
    recoil,
    refund_probe,
    relay_depth,
    release,
    release_clock,
    release_link,
    release_sample,
    remaining_listener,
    remaining_pair,
    repeated_release,
    return_calibration,
    return_clock,
    return_link,
    return_memory,
    return_reference,
    return_time,
    reverse_rate,
    rim_phase,
    ring_locality,
    rotation,
    route_phase,
    second_meeting,
    second_phase,
    second_question,
    second_sample,
    second_witness,
    sectors,
    self_start,
    separation_work,
    split,
    split_release,
    stop_energy,
    strict,
    ticks,
    time_reader,
    transport_clock,
    triplet_memory,
    turn_words,
    two_clocks,
    work_phase,
)
from .openwave.row_04 import confined, mobile, pair, persistence, pulse, survivor
from .quantum import instrument, patch, surface

ROOT = Path(__file__).resolve().parents[3]
LAW = Path(__file__).resolve().parent
ASSESSMENT = LAW / "assessment.json"


def _link(source: str) -> str:
    path, marker, fragment = source.partition("#")
    if source.startswith("https://"):
        return source
    return Path(os.path.relpath(ROOT / path, LAW)).as_posix() + marker + fragment


def evaluate():
    data = json.loads(ASSESSMENT.read_text(encoding="utf-8"))
    ids = [row["id"] for group in data["groups"] for row in group["criteria"]]
    if len(ids) != len(set(ids)):
        ev.fail("row ids repeat")
    for group in data["groups"]:
        for row in group["criteria"]:
            ev.check_row(group["id"], row)
    openwave = next(g for g in data["groups"] if g["id"] == "openwave")["criteria"]
    if [r["upstream_number"] for r in openwave] != list(range(1, 32)):
        ev.fail("the OpenWave group lists the 31 criteria in order")
    records = pulse.delivered()
    single, bound, two, phase_result = (
        pulse.verify(records),
        persistence.verify(),
        pair.verify(),
        phase.verify(),
    )
    count = sum(leg["moves"] for leg in single["route"].values())
    free = release.verify()
    clock = ticks.verify()
    returning = return_clock.verify()
    panel = current.verify()["tomography"]
    moving_panel = carried_current.verify()["panels"]
    coarse = backreaction.verify()["two_step"]
    steering = deflection.verify()["cases"][0]
    potential = dipole.verify()
    ranged = range_test.verify(potential["work_potential"])
    phase_work = work_phase.verify()
    thresholds = second_meeting.verify()["counts"]
    receipts = final_work.verify()["trials"]
    rates_11 = outside_work.verify()
    trapped = remaining_pair.verify()
    listening = remaining_listener.verify()
    spacing = repeated_release.verify()
    received = split_release.verify()
    bridges = bridge_field.verify()["counts"]
    circuits = circuit_clock.verify()["rows"]
    stored = circuit_memory.verify()
    renewed = circuit_return.verify()
    forecast = arrival_forecast.verify()
    transfer = coherent_transfer.verify()
    choice = delayed_choice.verify()
    depth = relay_depth.verify()["arms"]
    remote = distant_clock.verify()
    identity = electric_identity.verify()
    phase_from_clock = clock_phase.verify()
    first = first_light.verify()
    rate = holder_rate.verify()
    split_reading = split_exit.verify()
    after = settled.verify()
    comparison = calorimeter.verify()
    age = free_age.verify()
    departures = impulse.verify()
    repeat_visit = second_visit.verify()
    face = face_clocks.verify()
    signal = face_signal.verify()
    partner = quiet_partner.verify()
    three_readings = triplet.verify()
    coincidence = shared_launch.verify()["coincidence"]
    transport = five_receivers.verify()
    at_one = departures["high"]["to_one"]
    phase_record = age["free"]
    alternatives = phase_record["comparisons"]["pooled"]["joint"]
    free_work = comparison["energy"]
    arrival_order = comparison["flight"]
    delayed = comparison["memory"]["totals"]
    free_choice = comparison["late"]
    clock_work = comparison["clock"]
    moving = free_work["counts"]
    arms = after["audit"]["pooled"]
    writer_paths, work_survey = writer.verify()
    follow_up = polarized_release.verify()
    for row in circuits[:2]:
        assert abs(row["quiet"] - renewed["ideal"][row["word"]][0]) < 1e-13
    assert abs(circuits[8]["quiet"] - renewed["ideal_D"][0]) < 1e-13
    local_phase = release_link.verify()
    reach = ring_locality.verify()
    plateau = plateau_wave.verify()
    assert bridges["post_ledgers"] == trapped["post_ledgers"]
    assert bridges["one_cycle"] == len(reach["rings"]) == trapped["releases"]["openings"]
    assert rates_11["unfinished"] == trapped["openings"] == listening["unfinished"]
    assert trapped["post_ledgers"] == listening["one_pair_ledgers"]
    paired = second_phase.verify(phase_work["unit_angle"])["rows"]
    _, forward, reverse = [
        r for r in paired if r["price"] == 4 and r["probe"] == 1 and r["bit"] == 0
    ]
    samples = second_sample.verify()
    witness = second_witness.verify()
    routes = route_phase.verify(phase_work["unit_angle"])["cases"]
    circuit = loop.verify()
    signals = charge_unit.verify()
    angles = polarization.verify()["signs"]
    neutral = quiet_probe.verify()["cases"]
    times = return_time.verify()["panels"]
    inferred = time_reader.verify()["panels"]
    flight = flight_likelihood.verify()["runs"]["T"]
    dial = moving_dial.verify()["panels"][0]
    memory = return_memory.verify()["panels"]
    accounts = additive_work.verify()
    fixed = free_invariants.verify()["observations"]["forecast_ready_wait"]
    flow = cut_current.verify()["rows"]
    exits = paired_exits.verify()["panels"][0]["fair_setting"]
    home = home_phase.verify()["arms"]["home_waits"]
    late = clock_limit.verify()["prediction"]["late_ready_minus_wait"]
    reunion = four_phases.verify()["panels"]["home_waits"]
    paid_edges = refund_probe.verify()["arms"]
    located = locator.verify()
    splits = real_transfer.verify()["trials"]
    outside = rim_phase.verify()["rows"]
    payments = return_reference.verify()["rows"]
    quiet_ticks = second_question.verify()["panels"]
    first_pay = paid_launch.verify()
    pay_clock = paid_clocks.verify()
    pay_relay = paid_relay.verify(first_pay)
    pay_sign = paid_incoming.verify()["cases"][0]
    pay_late = paid_decay.verify()
    strict_pay = paid_strict.verify()["rows"]
    quiet_pair = quiet_arms.verify()
    quiet_signal = quiet_echo.verify()
    quiet_tomography = quiet_rank.verify()
    quiet_loss = quiet_decay.verify()
    wave_test = quiet_wave.verify(quiet_tomography, quiet_loss)["cases"][0]
    encounter_clock = release_clock.verify()["rows"]
    active, axial, *_ = outside_tick.verify()["rows"]
    clocks = two_clocks.verify()["listeners"]
    later = late_pair.verify()["listeners"]
    joint_reading = joint_phase.verify()["readings"][0]["readings"][0]
    triplet_test = triplet_memory.verify()
    draws = release_sample.verify()["arms"]
    many = many_signs.verify()["ten_each"]
    spontaneous = free_probe.verify()["preparations"]
    stops = stop_energy.verify()["rows"]
    rates = reverse_rate.verify()["fixed_yield"][0]["arms"]
    two_gaps = dual_clock.verify()
    response = central.verify()
    witnesses = listeners.verify()["both_ready"]
    lengths = separation_work.verify()["affine_clock_work"]
    winding_words = turn_words.verify()
    recurrent = return_link.verify()
    calibrated = return_calibration.verify()
    forecasts = free_phase.verify()["runs"]
    modes = first_return.verify()["panels"]
    currents = circulation.verify()["two_half_clocks"]
    gates = split.verify()
    directions = equal_range.verify()
    heading = recoil.verify()["common"][0]
    winding = rotation.verify()["phase"]
    outward = field.verify()["tests"][0]["same_contact"]
    shared = histories.verify()["shared_order"]
    shape = ball.verify(records)
    timing = spatial_clock.verify()["comparison"]
    controls = clock_control.verify()["cases"]
    floor = sectors.verify()["floor"]
    locality = instrument.verify()["locality"]
    release_bounds = outgoing.verify()["late"]
    separation = binding.verify()
    wave = dispersion.verify(records)
    static = green.verify()
    region = regional_source.verify()["home13"]
    phase_cases = strict.verify()["comparisons"]
    signed = cut.verify()
    minimum = encounter.verify()
    incoming = meeting.verify()
    carried = mobile.verify()["runs"]
    pair_cases = confined.verify()
    excess = survivor.verify()
    transported = transport_clock.verify()["direct"][0]["tests"][0]
    started = self_start.verify()["cases"]
    release_work = pair_energy.verify()
    copies = copy_work.verify()
    native_cycle = cycle.verify()["panels"][0]
    sampling = cycle_sample.verify()
    worst = max(abs(x) for b in sampling["bins"] for x in b["standard_errors"])
    composite = patch.verify()
    boundary = surface.verify()
    checks = {
        "parameters": ev.parameter_check(cand),
        "real_transfer": dict(
            status="pass",
            detail=(
                "The proof excludes exact halves on the original price grid. "
                f"Both gates resolve a half in {sum(x['share'] == '1/2' for x in splits)} "
                "controls with eighth-unit prices."
            ),
            source="model/candidate_laws/duet/openwave/REAL_TRANSFER.md",
        ),
        "rim_phase": dict(
            status="pass",
            detail=(
                f"Receiver 6 reads the signed change in {len(outside)} phase comparisons. "
                "The same response survives cancellation. A sign at 13 from the start gives zero."
            ),
            source="model/candidate_laws/duet/openwave/RIM_PHASE.md",
        ),
        "return_reference": dict(
            status="pass",
            detail=(
                f"Receiver 6 predicts {sum(len(r['paid']) for r in payments if r['writer'] != 'blank')} nonblank work totals "
                "from phase probabilities without either sign. The probe's return changes "
                "orientation with its sign. The other writer's phase keeps its orientation."
            ),
            source="model/candidate_laws/duet/openwave/RETURN_REFERENCE.md",
        ),
        "second_question": dict(
            status="pass",
            detail=(
                f"Changing the phase at 0 shifts the second ready probability at 6 by "
                f"{quiet_ticks[0]['contrast']:.5g} on singles. The same effect occurs with "
                "three like signs. The axial and distant controls give zero."
            ),
            source="model/candidate_laws/duet/openwave/SECOND_QUESTION.md",
        ),
        "second_meeting": dict(
            status="pass",
            detail=(
                f"Both pairs cancel almost surely in {', '.join(str(r['both']) for r in thresholds)} "
                "of 306 placements at zero through three spare units respectively."
            ),
            source="model/candidate_laws/duet/openwave/SECOND_MEETING.md",
        ),
        "final_work": dict(
            status="pass",
            detail=(
                f"After both cancellations, observer 11 can collect "
                f"{receipts[0]['halves_to_11']} or {receipts[3]['halves_to_11']} halves "
                "according to the orientation at 5–6. Extra reserve admits competing totals."
            ),
            source="model/candidate_laws/duet/openwave/FINAL_WORK.md",
        ),
        "outside_work": dict(
            status="pass",
            detail=(
                f"At one spare unit, {306 - rates_11['unfinished']} openings finish both "
                "cancellations. The limiting ready fraction at 11 identifies two, four or "
                f"six remaining halves. The closest predictions differ by {rates_11['closest_gap']:.6f}."
            ),
            source="model/candidate_laws/duet/openwave/OUTSIDE_WORK.md",
        ),
        "bridge_field": dict(
            status="pass",
            detail=(
                f"Of {bridges['openings']} surviving pairs, {bridges['one_cycle']} have a "
                f"circuit. On {bridges['unequal_comparisons']:,} unequal-load comparisons "
                "outside the circuit the opening and local loads fix the electric bill."
            ),
            source="model/candidate_laws/duet/openwave/BRIDGE_FIELD.md",
        ),
        "coherent_transfer": dict(
            status="pass",
            detail=(
                f"On selected histories the calculated fidelity is {transfer['fidelity']:.6f}, "
                f"above the two-level bound {transfer['rank_two_bound']}. Dephasing gives "
                f"{transfer['dephased']:.6f}. The histories are exceptionally rare."
            ),
            source="model/candidate_laws/duet/openwave/COHERENT_TRANSFER.md",
        ),
        "delayed_choice": dict(
            status="pass",
            detail=(
                f"Over {choice['trials']:,} launches with prescribed contacts, the aligned "
                f"score is {choice['live']['score']:.4f} against a classical limit of "
                f"{choice['classical']:.4f} for trusted inputs. Dephasing gives "
                f"{choice['control']['score']:.4f}."
            ),
            source="model/candidate_laws/duet/openwave/DELAYED_CHOICE.md",
        ),
        "face_gauss": dict(
            status="pass",
            detail=(
                "Two price readings fix a unit pulse within a common symmetric current model. "
                f"It predicts {signal['current']['held_out_bills']} more credits and all "
                f"{signal['current']['held_out_sums']} signed changes, including "
                f"{signal['recorded']} with both cancellations known. Free Maxwell "
                "evolution on the dual cell would leave this sum unchanged."
            ),
            source="model/candidate_laws/duet/openwave/face_signal/GAUSS.md",
        ),
        "face_arrival": dict(
            status="pass",
            detail=(
                "After cancellation at 13–14 the mean first-release tick count at 6 "
                "minus that at 15 has opposite signs on two routes. The magnitude is "
                f"at least {signal['launch']['ticks'][0]:.3f} even with every tag. "
                f"Native trials give {signal['ordinary']['L']['tick_gap']['mean']:+.3f} "
                f"and {signal['ordinary']['R']['tick_gap']['mean']:+.3f} with supplied preparation."
            ),
            source="model/candidate_laws/duet/openwave/face_signal/TRIGGER.md",
        ),
        "face_depth": dict(
            status="pass",
            detail=(
                f"Home 6 sees magnitude three on {signal['first']['magnitudes'][2]:,} "
                f"of {signal['first']['total']:,} first questions on face 5. "
                f"All five releases precede any ordinary transfer in {signal['first']['clean']:,} "
                f"trials against a prediction of {signal['clean']:.4%}."
            ),
            source="model/candidate_laws/duet/openwave/face_signal/DEPTH.md",
        ),
        "face_fork": dict(
            status="pass",
            detail=(
                "After a two-pair preparation 19 and 8 see separate releases. The chance "
                "of seeing a specified one alone at the next root question exceeds "
                f"{signal['fork']['one_only_lower_each']:.4f}. Stored work contributes."
            ),
            source="model/candidate_laws/duet/openwave/face_signal/FORK.md",
        ),
        "face_probe": dict(
            status="pass",
            detail=(
                "Reversing a trail changes the phase at 16 by "
                f"{signal['angle']:.6f} radians. Any one interruption erases the "
                "difference on the selected contacts. Signed crossing work also fits."
            ),
            source="model/candidate_laws/duet/openwave/face_signal/PROBE.md",
        ),
        "relay_depth": dict(
            status="pass",
            detail=(
                "At 18 a count of stable returns before payment distinguishes two "
                "pending releases from a single persistent rate. The two-stage "
                f"score is {depth['two']['score']:.4f} against a bound of 0.5625. "
                f"The slower single stage gives {depth['one']['score']:.4f}. "
                "The addresses and their relative frequencies are supplied."
            ),
            source="model/candidate_laws/duet/openwave/RELAY_DEPTH.md",
        ),
        "distant_clock": dict(
            status="pass",
            detail=(
                "At 10 the first mark has the same law. Two consecutive face answers "
                f"separate the openings by at least {remote['two_answer_gap']:.5g} "
                "in probability. A random admission control comes close."
            ),
            source="model/candidate_laws/duet/openwave/DISTANT_CLOCK.md",
        ),
        "clock_phase": dict(
            status="pass",
            detail=(
                f"Along twelve paths successive clock ratios identify {phase_from_clock['edges']} "
                "signed edges and predict the final phase. With identical terminal contrasts, "
                f"two preparations give a ready ratio of {phase_from_clock['clocks_at_two']:.6f} at 2."
            ),
            source="model/candidate_laws/duet/openwave/CLOCK_PHASE.md",
        ),
        "electric_identity": dict(
            status="pass",
            detail=(
                f"With one writing pair, {len(identity['routes'])} paths identify the endpoints "
                f"on all {identity['writer_pairs']} placements in the panel and recover the signed edges. "
                "Two pairs can hide a change in the movement price."
            ),
            source="model/candidate_laws/duet/openwave/ELECTRIC_IDENTITY.md",
        ),
        "holder_rate": dict(
            status="pass",
            detail=(
                f"At {rate['new']['moves']} payments the holders count {rate['new']['ticks']:,} "
                f"ticks against a mean of {rate['new']['mean_prediction']:,.1f}. "
                f"A fresh {rate['fixed']['out']} of 1,600 ready offers point outward. "
                "The initial direction imbalance fails to repeat."
            ),
            source="model/candidate_laws/duet/openwave/HOLDER_RATE.md",
        ),
        "split_exit": dict(
            status="pass",
            detail=(
                "The launch and reunion distributions with two residence clocks "
                "predict the six-route work profile. Mean exit alignment is "
                f"{split_reading['trials']['mean'][0]:.4f} against {split_reading['population'][0]:.4f} "
                f"predicted. One isotropic midpoint model requires at least {split_reading['charts'][-1]:.4f}."
            ),
            source="model/candidate_laws/duet/openwave/SPLIT_EXIT.md",
        ),
        "writer": dict(
            status="pass",
            detail=(
                f"Across {writer_paths['ordered_pairs']} ordered pairs the pulse selects the Green "
                f"mean before face repair. In {work_survey['runs']} guided histories the bills "
                "identify both endpoints or a blank. Only opposite poles admit this mean "
                "after full relaxation at fixed divergence."
            ),
            source="model/candidate_laws/duet/openwave/writer/README.md",
        ),
        "settled_work": dict(
            status="pass",
            detail=(
                f"Across {after['response']['settings']:,} ordered placements the mean signed "
                f"debit matches the graph prediction with faces held. In {after['records']['endpoint']['histories']} "
                "guided runs the two endpoint prices give the predicted bills. Repairing "
                "between moves reverses the means for both tested sources."
            ),
            source="model/candidate_laws/duet/openwave/settled/README.md",
        ),
        "settled_phase": dict(
            status="pass",
            detail=(
                f"On {after['interleaved']['paths']} guided routes from 8 to 18 the predicted "
                "terminal phase ratios decode the signed work by rounding. Two ten-step "
                "routes with the same bills and carrier tick laws predict different contrasts."
            ),
            source="model/candidate_laws/duet/openwave/settled/PRICE.md",
        ),
        "free_after_cancel": dict(
            status="pass",
            detail=(
                f"After a prepared arrival at 7, {arms['-1']['stable']} of {arms['-1']['trials']} "
                f"opposite trials give a stable first approval and {arms['-1']['refusal']} "
                f"give a later refusal. Neither occurs in {arms['1']['trials'] + arms['0']['trials']} "
                "like or blank controls. The offers after release are free."
            ),
            source="model/candidate_laws/duet/openwave/settled/FREE.md",
        ),
        "phase_transfer": dict(
            status="pass",
            detail=(
                "The first free comparison after an ordinary matched arrival gives move "
                f"probabilities {after['turn']['native']['held']['free']:.8f} and "
                f"{after['turn']['native']['split']['free']:.8f}. In a separate guided preparation "
                f"the first free cancellation scores differ by {after['first']['difference']['native']:.8f}. "
                "A phase between the two blocks alone cannot account for these changes."
            ),
            source="model/candidate_laws/duet/openwave/settled/BLIND.md",
        ),
        "free_work": dict(
            status="pass",
            detail=(
                f"All {len(free_work['trials'])} releases give the same net price change. "
                "Three closed trips calibrate a circulation subtraction. The residual work "
                "separates all eight openings and agrees with the neutral clock forecast."
            ),
            source="model/candidate_laws/duet/openwave/calorimeter/README.md",
        ),
        "moving_bill": dict(
            status="pass",
            detail=(
                f"The displacement and circulation terms recover {moving['moves']} of "
                f"{moving['moves']} actual transfer bills, including {moving['strict']} strict stops. "
                f"Using the present charges in place of the displacement misses {moving['active_misses']}."
            ),
            source="model/candidate_laws/duet/openwave/calorimeter/README.md",
        ),
        "clock_chart": dict(
            status="pass",
            detail=(
                f"The neutral kernel predicts {clock_work['signed']['all_pair_entries']:,} "
                "contact differences. With common monotone clock calibration the free ratio "
                "2.5 falls below the inverse geodesic distance bound of 2.5741."
            ),
            source="model/candidate_laws/duet/openwave/calorimeter/CHART.md",
        ),
        "phase_circuit": dict(
            status="pass",
            detail=(
                f"With one intervening face, the phase identifies the carrier credit. "
                f"The combined contrast has magnitude {comparison['phase']['target']} with "
                "the face held and with all three tested payees."
            ),
            source="model/candidate_laws/duet/openwave/calorimeter/PHASE_CREDIT.md",
        ),
        "writer_control": dict(
            status="pass",
            detail=(
                f"Two extra face answers select one of {comparison['source']['count']['paths']:,} "
                "simple paths. With additional pairs a probe can move or fail even at "
                "identical labelled face contrasts and identical total work."
            ),
            source="model/candidate_laws/duet/openwave/calorimeter/origin/README.md",
        ),
        "order_at_cancellation": dict(
            status="pass",
            detail=(
                f"Using free turns and the final answer at 5, observers recover the hidden "
                f"order in {arrival_order['totals']['correct']} of {len(arrival_order['trials'])} "
                f"releases. The gain over equal odds is "
                f"{arrival_order['log_ratios']['over_hidden_coin']:.2f} nats. "
                "The two orders give identical distributions for all earlier free answers."
            ),
            source="model/candidate_laws/duet/openwave/calorimeter/ARRIVAL.md",
        ),
        "delayed_question": dict(
            status="pass",
            detail=(
                f"Receiver 5 gets {delayed['correct']:,} of {delayed['trials']:,} questions right. "
                "A single bit fixed before the question with no other input falls short. "
                "Three symbols and shared randomness reproduce all eight tag probabilities."
            ),
            source="model/candidate_laws/duet/openwave/calorimeter/MEMORY.md",
        ),
        "free_question": dict(
            status="pass" if free_choice["checks"]["passes"] else "fail",
            detail=(
                f"Receiver 1 answers {free_choice['totals']['correct']:,} of "
                f"{free_choice['totals']['trials']:,} questions using the final setting and tag. "
                "All paths count. Every upper-plane route admits a three-symbol "
                "classical explanation for this tag with shared randomness."
            ),
            source="model/candidate_laws/duet/openwave/calorimeter/LATE.md",
        ),
        "first_exit": dict(
            status="pass",
            detail=(
                f"With reserve 9 on all four homes, reversing the source changes any "
                f"first-direction probability by less than {departures['limit']:.3g} "
                "on the tested opening. Near the floor one direction can be forbidden."
            ),
            source="model/candidate_laws/duet/openwave/impulse/BOUND.md",
        ),
        "first_exit_clock": dict(
            status="pass",
            detail=(
                f"Observer 1 answered ready {at_one['1']['yes']:,}/{at_one['1']['n']:,} "
                f"after a three-unit bill and {at_one['-1']['yes']:,}/{at_one['-1']['n']:,} "
                "after a refund. The arrival price predicts the shift."
            ),
            source="model/candidate_laws/duet/openwave/impulse/README.md",
        ),
        "first_exit_bias": dict(
            status="pass",
            detail=(
                f"On {departures['choices']['approved_odd']:,} approved contacts, "
                f"fair odds gain {departures['choices']['log_gain']['1']:.2f} nats over "
                "a price-scaled preference for a refund. The opposite slope still fits."
            ),
            source="model/candidate_laws/duet/openwave/impulse/BIAS.md",
        ),
        "first_exit_return": dict(
            status="pass",
            detail=(
                "The probabilities of completing the return on two selected paths change by factors "
                f"{departures['returns']['1 upper 0-1']['ratio']:.4f} and "
                f"{departures['returns']['1 upper 0-1-2']['ratio']:.4f}. "
                "The first crossing probability stays fixed."
            ),
            source="model/candidate_laws/duet/openwave/impulse/WORD.md",
        ),
        "axial_step": dict(
            status="pass",
            detail=(
                "With three spare halves the crossing rotation is invisible. A fourth "
                "permits a new turn. Separate delays recover three clock steps and a "
                "zero extra spatial step, and distinguish a compensated control."
            ),
            source="model/candidate_laws/duet/openwave/impulse/GRADIENT.md",
        ),
        "quiet_partner": dict(
            status="pass",
            detail=(
                "Excluding every question that names the changed home, observer 6 sees "
                f"tag 4 in {partner['single']['10']['without_face4']['bins']['all']['tag4']['observed']:.2%} "
                "of strict exits versus "
                f"{partner['single']['12']['without_face4']['bins']['all']['tag4']['observed']:.2%}. "
                "Both placements have the same loss law. Waits matter at fixed ready count."
            ),
            source="model/candidate_laws/duet/openwave/quiet_partner/README.md",
        ),
        "quiet_direction": dict(
            status="pass",
            detail=(
                "Complete dephasing matches the unsigned detector. Comparing one sign "
                "from 15 with the first-question cancellation at 6 gives "
                f"{partner['single']['10']['direction']['plus']} positive and "
                f"{partner['single']['10']['direction']['minus']} negative scores. "
                "Classical memory of the signed turns also fits."
            ),
            source="model/candidate_laws/duet/openwave/quiet_partner/TURNS.md",
        ),
        "quiet_mixed": dict(
            status="pass",
            detail=(
                "Three decay rates in calculated terminal probabilities give a mixed "
                f"contrast of {partner['double']['direct']['9']['interaction'][1]:.5f} "
                "on the withheld setting. Independent draws give "
                f"{partner['sample']['contrast']:.5f} ± {partner['sample']['standard_error']:.5f} "
                "(one standard error). Local orientation memory fits."
            ),
            source="model/candidate_laws/duet/openwave/quiet_partner/MIXED.md",
        ),
        "five_clocks": dict(
            status="pass",
            detail=(
                "Moving an opposing load from 12 to 16 reduces completed intervals from "
                "57,749 to 42,314 in 131,072 starts per placement. Keeping only returns "
                "without a competing approval predicts 42,021. The largest difference "
                f"among the tested readings is {face['counts']['max_filtered_residual']:.2f} "
                "empirical standard errors after that selection."
            ),
            source="model/candidate_laws/duet/openwave/face_clocks/README.md",
        ),
        "clock_cycle": dict(
            status="pass",
            detail=(
                "The first two cycle products miss one. Their pooled estimate is "
                f"{face['repeat']['first']['pooled']:.5f}. A separate sampler gives "
                f"{face['repeat']['second']['pooled']:.5f} [0.99192, 1.01554]. "
                "It excludes a persistent 2.5% deficit at nominal 95%. The clock "
                "comparison measures contact frequencies."
            ),
            source="model/candidate_laws/duet/openwave/face_clocks/CYCLE.md",
        ),
        "loss_phase": dict(
            status="pass",
            detail=(
                "Three sets of terminal probabilities predict the fourth. Changing which "
                "answers can end the interval isolates a phase of "
                f"{face['phase']['inverse']['angle']:.4f} radians per ready answer. "
                "A common detector and very precise probabilities are required. "
                "Selective loss with a local oscillator fits."
            ),
            source="model/candidate_laws/duet/openwave/face_clocks/PHASE.md",
        ),
        "visit_filter": dict(
            status="pass",
            detail=(
                f"After the same sign returns from 6 to 0, the ground rate changes from "
                f"{repeat_visit['rates']['1']['6']['p0']:.6f} to "
                f"{repeat_visit['rates']['1']['0']['p0']:.6f}. Both visits give "
                "0.0625 radians per ready answer and zero per wait in selected records. "
                "The rarest matches are calculated only."
            ),
            source="model/candidate_laws/duet/openwave/second_visit/FILTERS.md",
        ),
        "visit_price": dict(
            status="pass",
            detail=(
                f"All six next-answer forecasts fit the simultaneous 99% intervals "
                f"in {8 * repeat_visit['confirm']['per_batch']:,} fresh conditional launches. "
                "A debit at 0 leads to more ticks than a credit. The price-matched "
                "movement effect remains below sample resolution."
            ),
            source="model/candidate_laws/duet/openwave/second_visit/README.md",
        ),
        "visit_control": dict(
            status="pass",
            detail=(
                "The complementary single gives 473 matches in 599 informative pairs "
                "in the fresh draw. A loss of phase predicts half. The selection count "
                f"is low across both draws ({repeat_visit['counts']['combined']['observed'][4]} "
                f"against {repeat_visit['counts']['combined']['informative_expected']:.1f} "
                "expected). The discrepancy is unresolved."
            ),
            source="model/candidate_laws/duet/openwave/second_visit/ECHO.md",
        ),
        "three_receivers": dict(
            status="pass",
            detail=(
                f"Two damped responses at {three_readings['panels'][0]['angle']:.6f} and "
                f"{three_readings['panels'][1]['angle']:.6f} radians per ready answer at 6 "
                f"recover one step of {three_readings['clock']['signed_step']:.4f} with calibrated turns. "
                "Early probabilities at 15 predict late readings at 16 and 0. "
                "A single local oscillator with three exits fits."
            ),
            source="model/candidate_laws/duet/openwave/collective_modes/README.md",
        ),
        "five_receivers": dict(
            status="pass",
            detail=(
                f"Both signs give work {transport['1']['routes']['0432104012']['decoded']:.0f} "
                "from the nine-move phase. After two fully refunded trips, reversing "
                f"their order changes a vacancy's next tick probability by "
                f"{transport['-1']['order']['tick_gap']:.6f}. The six measured responses "
                "predict that change on selected routes."
            ),
            source="model/candidate_laws/duet/openwave/five_receivers/README.md",
        ),
        "shared_preparation": dict(
            status="pass",
            detail=(
                "Every three-receiver marginal agrees with independent launches. "
                f"The fourfold excess {coincidence['together']['1111'] - coincidence['iid']['1111']:.4g} "
                "comes from the supplied phase correlation and local turns alone."
            ),
            source="model/candidate_laws/duet/openwave/phase_control/README.md",
        ),
        "free_age": dict(
            status="pass",
            detail=(
                f"Across {phase_record['totals']['trials']:,} releases the best sampled "
                f"step is {phase_record['constant']['best_sampled_step']:.5f} radians per ready mark. "
                f"The independent {age['calibration']['predicted_step']:.5f} forecast gains "
                f"{alternatives['home']:.2f} nats over a clock that freezes away from home."
            ),
            source="model/candidate_laws/duet/openwave/free_age/README.md",
        ),
        "free_age_price": dict(
            status="pass",
            detail=(
                f"All {age['payment']['counts']['full_match']} price and setting matches "
                "give two work units for the pair. A charge offset preserves that sum."
            ),
            source="model/candidate_laws/duet/openwave/free_age/PAYMENT.md",
        ),
        "free_age_delay": dict(
            status="pass",
            detail=(
                "A rescaled question clock fits the free sample. On a separate guided "
                f"sample of {age['guided']['totals']['trials']:,}, even its best constant "
                f"rate loses over {-age['guided']['questions']['upper_log_gain']:.1f} nats."
            ),
            source="model/candidate_laws/duet/openwave/free_age/README.md",
        ),
        "first_light": dict(
            status="pass",
            detail=(
                f"On face 7, {len(first['detectors'])} listeners distinguish {len(first['sources'])} "
                f"source edges by bounded mean scores with a deadline of {first['deadline']:,} "
                "questions. Two more listeners test the identification."
            ),
            source="model/candidate_laws/duet/openwave/FIRST_LIGHT.md",
        ),
        "polarized_release": dict(
            status="pass",
            detail=(
                "On all aligned trials the receipt rate at 9 changes by "
                f"{follow_up['aligned']['all_gap']['observed']:.4f}. The reversed offer "
                f"gives {follow_up['reverse_hits']} arrivals. Ordinary payments suffice."
            ),
            source="model/candidate_laws/duet/openwave/POLARIZED_RELEASE.md",
        ),
        "arrival_forecast": dict(
            status="pass",
            detail=(
                f"After {forecast['shorter']['questions']} blocked comparisons per "
                "listener, agreement at 6 and 7 predicts a gap above "
                f"{forecast['shorter']['gap_lower']:.4f} in the probability of arrival at 8."
            ),
            source="model/candidate_laws/duet/openwave/ARRIVAL_FORECAST.md",
        ),
        "circuit_return": dict(
            status="pass",
            detail=(
                f"After {renewed['waits']} selected waits, the recurring triplet "
                f"comparison separates quiet probabilities by at least {renewed['quiet_lower']:.6g}. "
                f"Each match has probability below 10^{renewed['log10_support_upper']} per eligible release."
            ),
            source="model/candidate_laws/duet/openwave/CIRCUIT_RETURN.md",
        ),
        "circuit_clock": dict(
            status="pass",
            detail=(
                f"At matched prices the direction changes 17's next ready probability by "
                f"{circuits[1]['p17'] - circuits[0]['p17']:.6g}. At zero net winding "
                f"the order still changes it by {circuits[2]['p17'] - circuits[3]['p17']:.6g}."
            ),
            source="model/candidate_laws/duet/openwave/CIRCUIT_CLOCK.md",
        ),
        "circuit_memory": dict(
            status="pass",
            detail=(
                f"Balanced routes span {stored['prefix_rank']} real components before "
                f"and {stored['suffix_rank']} after the shared face record. A quantum "
                f"memory carrying all history across it needs {stored['dimension']} levels."
            ),
            source="model/candidate_laws/duet/openwave/CIRCUIT_MEMORY.md",
        ),
        "release_link": dict(
            status="pass",
            detail=(
                f"At nine ready answers, refund and rewrite give mean tag products "
                f"{local_phase['contrast_matched'][2][0]:.6f} and "
                f"{local_phase['contrast_matched'][2][1]:.6f}. The inferred turn is "
                f"{local_phase['inferred_angle']:.6f} radians."
            ),
            source="model/candidate_laws/duet/openwave/RELEASE_LINK.md",
        ),
        "ring_locality": dict(
            status="pass",
            detail=(
                f"On the {len(reach['rings'])} recurring rings, changing a link phase "
                "inside the ring leaves fresh exterior readings invariant without forwarded records."
            ),
            source="model/candidate_laws/duet/openwave/RING_LOCALITY.md",
        ),
        "plateau_wave": dict(
            status="pass",
            detail=(
                f"Three consecutive ready face records have probability at least "
                f"{plateau['three_ready_lower']:.7g} per release. Both directions and "
                f"all {plateau['payees_per_sign']} payees contradict one source-free "
                "Maxwell step per interval on both tested meshes."
            ),
            source="model/candidate_laws/duet/openwave/PLATEAU_WAVE.md",
        ),
        "remaining_pair": dict(
            status="pass",
            detail=(
                f"The surviving pair visits {trapped['joint_pairs']:,} joint locations across "
                f"{trapped['openings']} openings. Both signs of a face release recur on "
                f"{trapped['releases']['openings']} of them."
            ),
            source="model/candidate_laws/duet/openwave/REMAINING_PAIR.md",
        ),
        "remaining_listener": dict(
            status="pass",
            detail=(
                f"A mark on 10–11 recurs for every surviving pair. Across "
                f"{listening['one_pair_ledgers']:,} reachable ledgers, 11's mark and ready "
                "fraction distinguish all four outcomes in the long run."
            ),
            source="model/candidate_laws/duet/openwave/REMAINING_LISTENER.md",
        ),
        "repeated_release": dict(
            status="pass",
            detail=(
                f"For the pair at 3 and 10, bounds across {spacing['nodes']:,} configurations "
                "put the mean gap between releases on face 0 above 480 and below 3,300,000 "
                "face questions. Both directions recur with unbounded gaps."
            ),
            source="model/candidate_laws/duet/openwave/REPEATED_RELEASE.md",
        ),
        "split_release": dict(
            status="pass",
            detail=(
                f"Two outside homes can confirm both halves at one shared question. The "
                f"{received['native_sequences']} short routes give probability above "
                "1.52e-8 per release. A return payment breaks retention."
            ),
            source="model/candidate_laws/duet/openwave/SPLIT_RELEASE.md",
        ),
        "second_phase": dict(
            status="pass",
            detail=(
                f"Reversing the first pair changes the conditional product of two new phase "
                f"readings from {forward['same'][1]:.5f} to {reverse['same'][1]:.5f}. "
                "Each local distribution stays fixed. Opposite rotations erase the change."
            ),
            source="model/candidate_laws/duet/openwave/SECOND_PHASE.md",
        ),
        "second_sample": dict(
            status="pass",
            detail=(
                f"{sum(r['trials'] for r in samples):,} simulated attempts with fixed contacts "
                f"give products {samples[0]['product']:.4f} and {samples[1]['product']:.4f} "
                "on completed matches. All six arms fit simultaneous 99% bounds."
            ),
            source="model/candidate_laws/duet/openwave/SECOND_PHASE.md",
        ),
        "second_witness": dict(
            status="pass",
            detail=(
                f"A joint detector contrast of {witness['rows'][1]['witness']:.5f} exceeds "
                f"the separable bound {witness['visibility']:.5f} under the calibrated "
                "two-level measurement. Both readings come from one contact."
            ),
            source="model/candidate_laws/duet/openwave/SECOND_WITNESS.md",
        ),
        "route_phase": dict(
            status="pass",
            detail=(
                f"Signed work, turns and ready or wait records predict both paired phase "
                f"comparisons on {len(routes)} routes, including a crossing before the last repair."
            ),
            source="model/candidate_laws/duet/openwave/ROUTE_PHASE.md",
        ),
        "paid_launch": dict(
            status="pass",
            detail=(
                "At equal mean questions and ticks the difference in first payments "
                f"to 6 versus 4 changes by {first_pay['change']:.6g}. The signed "
                f"next ready score has gain {first_pay['gain']:.6f}. Waits reverse the sign."
            ),
            source="model/candidate_laws/duet/openwave/PAID_LAUNCH.md",
        ),
        "paid_incoming": dict(
            status="pass",
            detail=(
                "A double arriving from 1 changes which like sign receives a payment. "
                f"The short contrast {pay_sign['short_split']:.5g} becomes "
                f"{pay_sign['split']:.5g} when all first exits count. "
                "The edge debit and the sending detector answers agree."
            ),
            source="model/candidate_laws/duet/openwave/PAID_INCOMING.md",
        ),
        "paid_clocks": dict(
            status="pass",
            detail=(
                f"{len(pay_clock['discounts'])} averages from either source clock predict "
                "all three recipient probabilities. A stochastic rule on the question "
                "count reproduces the marginals and fails the joint comparison."
            ),
            source="model/candidate_laws/duet/openwave/PAID_CLOCKS.md",
        ),
        "paid_relay": dict(
            status="pass",
            detail=(
                "On a relay's first ready tick, 15 versus 7 reproduces the payment "
                f"contrast at 6 versus 4 with gain {pay_relay['gain']:.7g}. "
                "A first question at the terminal alone can reverse the sign."
            ),
            source="model/candidate_laws/duet/openwave/PAID_RELAY.md",
        ),
        "paid_strict": dict(
            status="pass",
            detail=(
                "With one phase answer retained, the next specified reserve offer to 2 "
                f"pays with probabilities {strict_pay['plus'][0]['payment']:.6f} and "
                f"{strict_pay['minus'][0]['payment']:.6f}. "
                "The split vanishes at fixed second tag or on erasing the first."
            ),
            source="model/candidate_laws/duet/openwave/PAID_STRICT.md",
        ),
        "paid_decay": dict(
            status="pass",
            detail=(
                "A moving half loses fresh contrast at fixed clock types. "
                "After cancellation the arm difference in late payments to each listener "
                f"approaches {pay_late['two_halves']['cancellation']['ticks']['contrast']:.5g} "
                "per matched tick and is balanced by equal reverse traffic."
            ),
            source="model/candidate_laws/duet/openwave/PAID_DECAY.md",
        ),
        "quiet_arms": dict(
            status="pass",
            detail=(
                "With the first two answer laws matched separately at 7 and 15, "
                "their third probabilities change by about "
                f"{quiet_pair['third_differences'][0]} and {quiet_pair['third_differences'][1]} "
                "parts per trillion. Matching the source's answers and signed turns "
                "removes the outside contrast on this fixed floor."
            ),
            source="model/candidate_laws/duet/openwave/QUIET_ARMS.md",
        ),
        "quiet_echo": dict(
            status="pass",
            detail=(
                "With stationary spectators the first two answers at 15 agree. "
                "Changing the phase at 0 shifts the third ready probability by "
                f"{quiet_signal['rows'][1]['third']:.3g}. Each link needs at least "
                "two load offers for this single unselected reading."
            ),
            source="model/candidate_laws/duet/openwave/QUIET_ECHO.md",
        ),
        "quiet_rank": dict(
            status="pass",
            detail=(
                "With 6 and 15 prepared in the ground ray, three answer statistics at "
                f"15 have rank {quiet_tomography['rank']} on the score-one plane at 0. "
                "When all three individual rates agree, the first wait together "
                "with the third ready answer can still distinguish the launches."
            ),
            source="model/candidate_laws/duet/openwave/QUIET_RANK.md",
        ),
        "quiet_decay": dict(
            status="pass",
            detail=(
                "At fixed local sectors the centered effect contracts by a factor at most "
                f"{quiet_loss['question_factor']} per question or {quiet_loss['tick_factor']} "
                "per ready tick. After 600,000 discarded ticks the two-arm launch "
                "changes any fresh binary probability by less than 5e-20."
            ),
            source="model/candidate_laws/duet/openwave/QUIET_DECAY.md",
        ),
        "quiet_memory": dict(
            status="pass",
            detail=(
                f"The phase contrast recurs within every {9 ** len(quiet_signal['path'])} "
                "delays on either clock. Only the distribution of fixed clock types "
                f"survives at fixed accuracy. At {floor['questions']} fresh questions per "
                "home the joint error for twenty calls is below 0.15%."
            ),
            source="model/candidate_laws/duet/openwave/QUIET_MEMORY.md",
        ),
        "quiet_wave": dict(
            status="pass",
            detail=(
                "A stable zero-current Maxwell cell with a fixed step per local mark "
                "and an affine detector misses the quiet phase contrast at one of "
                f"{wave_test['contrasts']} delays by more than {wave_test['error_above']}. "
                "Damping, a changing clock and other sources remain possible."
            ),
            source="model/candidate_laws/duet/openwave/QUIET_WAVE.md",
        ),
        "release_clock": dict(
            status="pass",
            detail=(
                "With the third sign at 13, release rates agree. The predicted difference "
                f"in work-1 probability per release is {encounter_clock[-1]['contrast']['work_one_given_release']:.5f}. "
                f"Fresh draws give {draws[0]['work_one']} and {draws[1]['work_one']} such "
                f"answers in {draws[0]['trials']} openings per arm."
            ),
            source="model/candidate_laws/duet/openwave/RELEASE_CLOCK.md",
        ),
        "outside_tick": dict(
            status="pass",
            detail=(
                f"At 15 the second ready probability changes by {active['delta_total']:.3g}. "
                f"Load questions with 6 contribute {active['delta_direct']:.3g}. "
                f"On the axial port this contribution vanishes and the total at 16 is {axial['delta_total']:+.3g}."
            ),
            source="model/candidate_laws/duet/openwave/OUTSIDE_TICK.md",
        ),
        "two_clocks": dict(
            status="pass",
            detail=(
                "With equal launch payments and work distributions, each of 2 and 5 gains "
                f"at least {math.floor(min(row['per_opening'][0] for row in clocks) * 1e9) / 1e9:g} "
                "per opening in its early score. The first answer after many ticks loses the contrast."
            ),
            source="model/candidate_laws/duet/openwave/TWO_CLOCKS.md",
        ),
        "late_pair": dict(
            status="pass",
            detail=(
                "Two questions after a late tick, the launch contrast tends to "
                f"{later[0]['contrast']:.4g} at both 2 and 5. Long tick records distinguish the same "
                "two classes. The class alone leaves the launch uncertain."
            ),
            source="model/candidate_laws/duet/openwave/LATE_PAIR.md",
        ),
        "joint_phase": dict(
            status="pass",
            detail=(
                f"At 6 and 5 the mean phase product is ±{joint_reading['product'][0]:.6f} "
                f"on matches of probability {joint_reading['match']:.4g}. Independent signs "
                "give zero. Two local readings predict the whole difference."
            ),
            source="model/candidate_laws/duet/openwave/JOINT_PHASE.md",
        ),
        "triplet_memory": dict(
            status="pass",
            detail=(
                f"The early readiness contrast at 6 is {triplet_test['movement'][0]['contrast']:.5g}. "
                f"After {triplet_test['turns_for_one_in_a_thousand']:,} nonaxial turns and another "
                "holder tick, knowing the launch improves fresh predictions by at most .001 "
                "in mean total variation given the records."
            ),
            source="model/candidate_laws/duet/openwave/TRIPLET_MEMORY.md",
        ),
        "free_probe": dict(
            status="pass",
            detail=(
                "The two movements are impossible for a like or absent source. "
                f"An opposite sign gives probability at least {math.floor(spontaneous[1]['hit_lower_bound'] * 1e9) / 1e9:g} "
                "in the specified opening."
            ),
            source="model/candidate_laws/duet/openwave/FREE_PROBE.md",
        ),
        "many_signs": dict(
            status="pass",
            detail=(
                "Equal completed payments allow regional totals "
                f"{many['positive']['cut_charge']} and {many['shifted']['cut_charge']}. "
                "Which home records a work answer separates them."
            ),
            source="model/candidate_laws/duet/openwave/MANY_SIGNS.md",
        ),
        "locator": dict(
            status="pass",
            detail=(
                f"{located['codes']['fixed_with_empty']} fixed binary tests distinguish "
                "40 signed positions and a blank. After home 0's 256th ready answer "
                f"the two releases give positive signs at {located['trials']['D']['decoded'][0]} "
                f"and {located['trials']['T']['decoded'][0]}. All 60 stabilized readings agree."
            ),
            source="model/candidate_laws/duet/openwave/LOCATOR.md",
        ),
        "refund_probe": dict(
            status="pass",
            detail=(
                "Observers 15 and 8 distinguish the two repairs with opposite payment contrasts. "
                f"Two probes predict {2 * sum(len(a['edges']) for a in paid_edges.values())} "
                "fully funded costs from payments to third homes."
            ),
            source="model/candidate_laws/duet/openwave/REFUND_PROBE.md",
        ),
        "clock_limit": dict(
            status="pass",
            detail=(
                "Fixed detector means converge on home and holder ready clocks for the free sign. "
                f"The predicted late response difference lies between {math.floor(late[0] * 1e6) / 1e6:.6f} "
                f"and {math.ceil(late[1] * 1e6) / 1e6:.6f}."
            ),
            source="model/candidate_laws/duet/openwave/CLOCK_LIMIT.md",
        ),
        "four_phases": dict(
            status="pass",
            detail=(
                "Two frequencies on each clock fix the extra interval on the ideal calibration. "
                f"With three waits at home the traveller reads {reunion['traveller_trip']} ticks "
                f"and home reads {reunion['home_trip']}. A flat inertial interpretation fails."
            ),
            source="model/candidate_laws/duet/openwave/FOUR_PHASES.md",
        ),
        "free_invariants": dict(
            status="pass",
            detail=(
                "At the fixed mobile opening the two travelling blocks exhaust conserved means "
                "in the tested class. A mixed input predicts upper verdicts near "
                f"{fixed[0]['upper']:.6f} after ready and {fixed[1]['upper']:.6f} after wait."
            ),
            source="model/candidate_laws/duet/openwave/FREE_INVARIANTS.md",
        ),
        "cut_current": dict(
            status="pass",
            detail=(
                f"Across {len(flow)} transits the middle transfer carries net work "
                f"{flow[0]['from_collectors'][1]:g}, {flow[1]['from_collectors'][1]:g} or "
                f"{flow[2]['from_collectors'][1]:g} on the same route. Three payees check the balance."
            ),
            source="model/candidate_laws/duet/openwave/CUT_CURRENT.md",
        ),
        "paired_exits": dict(
            status="pass",
            detail=(
                f"Hiding a shared setting gives motion covariance {exits['covariance']:.8f}. "
                "Independent local turns reproduce it. It vanishes at matched ready answers."
            ),
            source="model/candidate_laws/duet/openwave/PAIRED_EXITS.md",
        ),
        "home_phase": dict(
            status="pass",
            detail=(
                f"Two phase clocks give {home['material_trip']} ticks away and "
                f"{home['home']['principal']:.0f} at home on the first branch. "
                f"A later home solution at {home['home']['reflected']:.4f} remains possible."
            ),
            source="model/candidate_laws/duet/openwave/HOME_PHASE.md",
        ),
        "additive_work": dict(
            status="pass",
            detail=(
                f"The {accounts['linear_system']['contacts']} bills have rank "
                f"{accounts['linear_system']['rank']}. In the tested additive class no separate "
                "conserved energy of the hand survives."
            ),
            source="model/candidate_laws/duet/openwave/ADDITIVE_WORK.md",
        ),
        "stop_energy": dict(
            status="pass",
            detail=(
                f"All {len(stops)} matched stops release {stops[0]['corrected_work']:g} work units "
                "after the edge correction. The hand meter still distinguishes arrival histories."
            ),
            source="model/candidate_laws/duet/openwave/STOP_ENERGY.md",
        ),
        "reverse_rate": dict(
            status="pass",
            detail=(
                "At equal refund probability, home 0 supplies the only wait with conditional probability "
                f"{rates[0]['reverse']['home_0_waited_given_one']:.6f} or "
                f"{rates[1]['reverse']['home_0_waited_given_one']:.6f}."
            ),
            source="model/candidate_laws/duet/openwave/REVERSE_RATE.md",
        ),
        "dual_clock": dict(
            status="pass",
            detail=(
                f"Nine calibrated readings recover phase advances of {two_gaps['low']:.6f} and "
                f"{two_gaps['high']:.6f} radians per tick in a returning vacancy after link correction."
            ),
            source="model/candidate_laws/duet/openwave/DUAL_CLOCK.md",
        ),
        "moving_dial": dict(
            status="pass",
            detail=(
                f"Observer 2 infers {dial['inferred']['angle']:.4f} radians per extra tick at 1. "
                "Moving the same ticks before arrival removes the advance."
            ),
            source="model/candidate_laws/duet/openwave/MOVING_DIAL.md",
        ),
        "flight_likelihood": dict(
            status="pass",
            detail=(
                f"Over {flight['questions']:,} travelling clock answers the native log likelihood "
                f"relative to disabling phase is {flight['scores']['disabled']['native_minus']:.3f} nats."
            ),
            source="model/candidate_laws/duet/openwave/FLIGHT_LIKELIHOOD.md",
        ),
        "return_memory": dict(
            status="pass",
            detail=(
                f"Eight refund probabilities exclude four classical memory states in {len(memory)} "
                "tests with fixed transitions. The full family excludes every fixed finite count."
            ),
            source="model/candidate_laws/duet/openwave/RETURN_MEMORY.md",
        ),
        "time_reader": dict(
            status="pass",
            detail=(
                f"Return deadlines recover {inferred[0]['early_rank']} components including normalization. "
                f"They predict work tag zero at 15 with probability {inferred[0]['work_direct'][0]:.6f} "
                "in a separate cancellation test."
            ),
            source="model/candidate_laws/duet/openwave/TIME_READER.md",
        ),
        "return_time": dict(
            status="pass",
            detail=(
                f"Observer 0 expects {times[0]['T']['0']['mean']:.5f} ticks for a double and "
                f"{times[1]['T']['0']['mean']:.5f} for a vacancy. Observer 6 has one geometric law."
            ),
            source="model/candidate_laws/duet/openwave/RETURN_TIME.md",
        ),
        "quiet_probe": dict(
            status="pass",
            detail=(
                f"At 2 the payment probability changes by {neutral[0]['difference']['9']:.8f}. "
                "The same comparison through 8 gives zero change."
            ),
            source="model/candidate_laws/duet/openwave/QUIET_PROBE.md",
        ),
        "charge_unit": dict(
            status="pass",
            detail=(
                f"Work fixes an integer in {len(signals['matched'])} comparisons. A mean of one half "
                "from whole passages requires a work excess of at least one quarter."
            ),
            source="model/candidate_laws/duet/openwave/CHARGE_UNIT.md",
        ),
        "polarization": dict(
            status="pass",
            detail=(
                f"Two axes {angles[0]['axes_angle']:.6f} radians apart are inferred from motion "
                "of a third sign after cancellation."
            ),
            source="model/candidate_laws/duet/openwave/POLARIZATION.md",
        ),
        "loop": dict(
            status="pass",
            detail=(
                f"The travelling sign gives a relative phase of {circuit['calibrated_angle']:.6f} radians "
                f"at cancellation. All {len(circuit['panels'])} sign and direction combinations obey the "
                "payment prediction. A face repair removes the shift."
            ),
            source="model/candidate_laws/duet/openwave/LOOP.md",
        ),
        "central": dict(
            status="pass",
            detail=(
                f"Four ticks isolate the central angle on {response['nonzero_modes']} of "
                f"{response['span']} real coordinates. Both histories retain the same unequal attenuation."
            ),
            source="model/candidate_laws/duet/openwave/CENTRAL.md",
        ),
        "listeners": dict(
            status="pass",
            detail=(
                f"The two witnesses see both marks with probability {witnesses[0]:.6f} or "
                f"{witnesses[1]:.6f}. Holding the common receiver's coarse tag fixed removes the contrast."
            ),
            source="model/candidate_laws/duet/openwave/LISTENERS.md",
        ),
        "turn_words": dict(
            status="pass",
            detail=(
                f"Receiver 1 distinguishes a near minus sign from the reference at tag 4 "
                f"({winding_words['driven']['phase'][4]:.6f} versus "
                f"{winding_words['reference']['phase'][4]:.6f}). Whole-history exchange signs cancel."
            ),
            source="model/candidate_laws/duet/openwave/TURN_WORDS.md",
        ),
        "separation_work": dict(
            status="pass",
            detail=(
                f"The farthest cost is 4. Linear calibration on the live and blank return clocks predicts "
                f"{lengths['live']['predicted_work'][1]:.3f} and {lengths['blank']['predicted_work'][1]:.3f}."
            ),
            source="model/candidate_laws/duet/openwave/SEPARATION_WORK.md",
        ),
        "return_link": dict(
            status="pass",
            detail=(
                f"The first question after a marked departure gives a return with probability "
                f"{recurrent['first_question_return']:.6f}. For both signs, receivers 1 and 4 "
                "predict the phase contrast at 6 including misses."
            ),
            source="model/candidate_laws/duet/openwave/RETURN_LINK.md",
        ),
        "return_calibration": dict(
            status="pass",
            detail=(
                f"A blank and a refund at 1 give {calibrated['angle']:.6f} radians per link unit, "
                f"{calibrated['clock_step']:.6f} per extra tick and inverse price "
                f"{calibrated['inverse_price']:.6f}. Five other comparisons agree."
            ),
            source="model/candidate_laws/duet/openwave/RETURN_CALIBRATION.md",
        ),
        "free_phase": dict(
            status="pass",
            detail=(
                f"On {sum(r['all']['moves'] for r in forecasts.values())} archived moves, "
                f"the predicted angle gains {sum(r['all']['log_vs']['deleted'] for r in forecasts.values()):.2f} "
                "nats over zero. Two crossings account for most of the gain."
            ),
            source="model/candidate_laws/duet/openwave/FREE_PHASE.md",
        ),
        "first_return": dict(
            status="pass",
            detail=(
                f"With earlier holds included, the {len(modes)} first-exit frequencies span "
                f"{min(r['modes']['radians_per_tick'] for r in modes):.5f} to "
                f"{max(r['modes']['radians_per_tick'] for r in modes):.5f} radians per holder tick. "
                "Every oscillatory mode decays."
            ),
            source="model/candidate_laws/duet/openwave/FIRST_RETURN.md",
        ),
        "circulation": dict(
            status="pass",
            detail=(
                f"Two released halves give a loop sum of {currents['tail_sum']:+.7f} on the "
                f"tail clocks and {currents['head_sum']:+.7f} on the head clocks. "
                "Matched ready comparisons remove the bias."
            ),
            source="model/candidate_laws/duet/openwave/CIRCULATION.md",
        ),
        "split": dict(
            status="pass",
            detail=(
                f"Across {len(gates['cases'])} cases the two gates resolve whole passages. "
                f"The return phase indicators have covariance {gates['covariance']:.8f} after route mixing."
            ),
            source="model/candidate_laws/duet/openwave/SPLIT.md",
        ),
        "work_phase": dict(
            status="pass",
            detail=(
                f"A phase step of {phase_work['unit_angle']:.6f} radians at one crossing predicts "
                "the response of the returning single for both signs and a repeated passage."
            ),
            source="model/candidate_laws/duet/openwave/WORK_PHASE.md",
        ),
        "dipole": dict(
            status="pass",
            detail=(
                f"On {potential['probes']['histories']:,} conditional histories the mean over six "
                "source routes gives the graph potential predicted by a reserve pulse."
            ),
            source="model/candidate_laws/duet/openwave/DIPOLE.md",
        ),
        "range_test": dict(
            status="pass",
            detail=(
                f"The ratio on the two interior shells is {ranged['observed_shell2_to_shell1']}. "
                "Flat chords predict 0.292893 and the round point-source comparison gives 0.316228."
            ),
            source="model/candidate_laws/duet/openwave/RANGE_TEST.md",
        ),
        "recoil": dict(
            status="pass",
            detail=(
                f"Each matched heading has probability {heading['move_to_0_15_16'][0]:.8f} "
                "per ready tick. Changing incoming phase changes readiness."
            ),
            source="model/candidate_laws/duet/openwave/RECOIL.md",
        ),
        "backreaction": dict(
            status="pass",
            detail=(
                f"All {coarse['coarse_histories']} two-contact weights survive removing the joint sign "
                "when phase replies 0 and 3 are pooled. Separate replies detect its removal."
            ),
            source="model/candidate_laws/duet/openwave/BACKREACTION.md",
        ),
        "deflection": dict(
            status="pass",
            detail=(
                "After the face pays, like signs at the reserve floor give a hit toward 0 with "
                f"probability {steering['arms'][0]['hit']:.6f}. Reversing one sign redirects it toward 3."
            ),
            source="model/candidate_laws/duet/openwave/DEFLECTION.md",
        ),
        "equal_range": dict(
            status="pass",
            detail=(
                f"Across {directions['preparations']} preparations the source route controls the bias "
                "between two steps at the same contact range."
            ),
            source="model/candidate_laws/duet/openwave/EQUAL_RANGE.md",
        ),
        "carried_current": dict(
            status="pass",
            detail=(
                f"Across {sum(c['checks'] for c in moving_panel)} sign and word combinations, "
                f"the carried response has rank {moving_panel[0]['certified_rank']}. "
                "The returning single detects the link."
            ),
            source="model/candidate_laws/duet/openwave/CARRIED_CURRENT.md",
        ),
        "encounter": dict(
            status="pass",
            detail=(
                f"All {minimum['meeting_records']:,} terminal path and meeting combinations for "
                f"{minimum['opening_pairs']} ordered openings leave two mobile halves."
            ),
            source="model/candidate_laws/duet/openwave/ENCOUNTER.md",
        ),
        "meeting": dict(
            status="pass",
            detail=(
                f"At separation {incoming['distance']} the two receivers can spend the release. "
                "Without the incoming crossings, prior reserves can imitate both payments."
            ),
            source="model/candidate_laws/duet/openwave/MEETING.md",
        ),
        "cycle": dict(
            status="pass",
            detail=(
                f"All {native_cycle['checked_ages']} ages agree with the predicted phase step. "
                "A stationary hand gives the same conditional response."
            ),
            source="model/candidate_laws/duet/openwave/CYCLE.md",
        ),
        "cycle_sample": dict(
            status="pass",
            detail=(
                f"With {sampling['per_age']:,} draws per age and arm, all ten counts agree "
                f"within {worst:.2f} standard errors. These are conditional draws."
            ),
            source="model/candidate_laws/duet/openwave/CYCLE.md",
        ),
        "pair_energy": dict(
            status="pass",
            detail=(
                f"Cancellation releases {release_work['pair_release']:g} work units including the seam. "
                f"The neutral log ready ratio is {release_work['inverse_price']:.4f}."
            ),
            source="model/candidate_laws/duet/openwave/PAIR_ENERGY.md",
        ),
        "copy_work": dict(
            status="pass",
            detail=(
                f"The {copies['stable']['signed_circuits']} nonzero stable closed trails each cost ten. "
                f"Adding two gives costs {', '.join(copies['stable']['ordered_sums'])}. "
                "Home 13's ready probability distinguishes erasure and reinforcement."
            ),
            source="model/candidate_laws/duet/openwave/COPY_WORK.md",
        ),
        "self_start": dict(
            status="pass",
            detail=(
                f"On both signs the fifth tick gives phase magnitude "
                f"{started[0]['direct'][3]['inferred_phase_magnitude']:.4f}. "
                "Another port turn changes the equal-age reading."
            ),
            source="model/candidate_laws/duet/openwave/SELF_START.md",
        ),
        "mobile": dict(
            status="pass",
            detail=(
                f"Two panels recover D and T in releases with {carried['D']['moves']} and "
                f"{carried['T']['moves']} moves. Both detect loss of D under the reset control."
            ),
            source="model/candidate_laws/duet/openwave/row_04/MOBILE.md",
        ),
        "confined": dict(
            status="pass",
            detail=(
                f"At fixed reserve all {pair_cases['antipodes']['reachable']} far configurations "
                "retain both signs. All close ones admit cancellation."
            ),
            source="model/candidate_laws/duet/openwave/row_04/CONFINED.md",
        ),
        "survivor": dict(
            status="pass",
            detail=(
                f"All {excess['delivery']['recipients']} observers match "
                f"{len(excess['counted_route'])} displacements after a recorded cancellation. "
                "A price-only predictor remains competitive."
            ),
            source="model/candidate_laws/duet/openwave/row_04/SURVIVOR.md",
        ),
        "transport_clock": dict(
            status="pass",
            detail=(
                f"After a transfer, opposite input phases give ready probabilities "
                f"{transported['ready_quadratures'][0]:.6f} and "
                f"{transported['ready_quadratures'][1]:.6f} at 6. Holding removes the contrast."
            ),
            source="model/candidate_laws/duet/openwave/TRANSPORT_CLOCK.md",
        ),
        "cut": dict(
            status="pass",
            detail=(
                f"All {sum(signed['paths_at_minimum'].values())} signed paths attain the minimum spare "
                "work. At the standard budget every balanced load opening settles almost surely."
            ),
            source="model/candidate_laws/duet/openwave/CUT.md",
        ),
        "patch": dict(
            status="pass",
            detail=(
                f"Both groupings agree on all {composite['groups']['(01)2']['joint_bins']} "
                "boundary and clock probabilities."
            ),
            source="model/candidate_laws/duet/quantum/PATCH.md",
        ),
        "surface": dict(
            status="pass",
            detail=(
                f"Three panels recover {boundary['counts'][-1]} hidden packets. "
                "The thinner exterior misses a change of phase."
            ),
            source="model/candidate_laws/duet/quantum/SURFACE.md",
        ),
        "instrument": dict(
            status="pass",
            detail=(
                "An outside change leaves outcome 4 at home 2 unchanged. Changing the sender "
                f"moves its probability from {locality['receiver_p4'][0]:.6f} to {locality['receiver_p4'][2]:.6f}."
            ),
            source="model/candidate_laws/duet/quantum/INSTRUMENT.md",
        ),
        "strict": dict(
            status="pass",
            detail=(
                f"All {len(phase_cases)} settings resolve the joint sign on a prepared pair. "
                "The ordinary conditional phase contrast reverses with the partner's block."
            ),
            source="model/candidate_laws/duet/openwave/STRICT.md",
        ),
        "regional_source": dict(
            status="pass",
            detail=(
                f"The ready probability slope at 13 is {region['ready_probability']:.6f}. "
                "The opposite face reverses sign. The two fixed charts give zero area response."
            ),
            source="model/candidate_laws/duet/geometry/SOURCE.md",
        ),
        "outgoing": dict(
            status="pass",
            detail=(
                "At question 1,024 with 14, the probability of a tick at 13 falls by more than "
                f"{release_bounds['all_phase_ready_deficit_lower']} against the quiet control."
            ),
            source="model/candidate_laws/duet/openwave/OUTGOING.md",
        ),
        "binding": dict(
            status="pass",
            detail=(
                f"On {separation['placements']:,} placements, the late signal of disconnection "
                f"has probability {separation['loose']} within 1e−12. A connected cluster gives zero."
            ),
            source="model/candidate_laws/duet/openwave/BINDING.md",
        ),
        "dispersion": dict(
            status="pass",
            detail=(
                f"The archive gives {wave['holder_marks']:,} holder marks. Both local clocks give "
                "decaying modes for this conditional position response."
            ),
            source="model/candidate_laws/duet/openwave/DISPERSION.md",
        ),
        "green": dict(
            status="pass",
            detail=(
                f"After {static['probes']:,} marks the reciprocal visit contrast recovers the "
                f"real-flow profile on {static['reciprocal_cases']} pairs. The binary price gives "
                "one independent centred reading."
            ),
            source="model/candidate_laws/duet/openwave/GREEN.md",
        ),
        "histories": dict(
            status="pass",
            detail=(
                f"The 20 recipients agree on {shared['events']:,} events. "
                f"Their records leave {shared['incomparable_pairs']:,} pairs unordered."
            ),
            source="model/candidate_laws/duet/openwave/HISTORIES.md",
        ),
        "ball": dict(
            status="pass",
            detail=(
                f"All {shape['directed_moves']:,} moves give the two moment formulas. "
                f"The corresponding curvatures are {shape['charts'][0]['curvature']:.6f} and 1."
            ),
            source="model/candidate_laws/duet/README.md#where-curvature-enters",
        ),
        "spatial_clock": dict(
            status="pass",
            detail=(
                f"Observer 13 measures {timing['observer13']['observed']:.3f} ± "
                f"{timing['observer13']['SE']:.3f} against {timing['raw']:.3f} for total movement. "
                "Both complete descriptions fit."
            ),
            source="model/candidate_laws/duet/geometry/CLOCK.md",
        ),
        "pulse": dict(
            status="pass",
            detail=f"{count} handoffs across {single['visited_homes']} homes.",
            source="model/candidate_laws/duet/openwave/row_04/pulse.json",
        ),
        "persistence": dict(
            status="pass",
            detail=f"The late ready probability gap exceeds {bound['ready_probability_gap_lower']}.",
            source="model/candidate_laws/duet/openwave/row_04/README.md",
            certificate=bound,
        ),
        "pair": dict(
            status="pass",
            detail=f"{two['escapes']} of {two['trials']} releases separate first.",
            source="model/candidate_laws/duet/openwave/row_04/pair.json",
        ),
        "phase": dict(
            status="pass",
            detail=f"All {len(phase_result['cases'])} crossed preparations match the prediction. Only the odd exchange carries the hand.",
            source="model/candidate_laws/duet/openwave/README.md",
        ),
        "release": dict(
            status="pass",
            detail=f"At observer 2 the source changes a first-contact probability by more than {free['receiver_only']['unconditional_probability_gap_lower']}.",
            source="model/candidate_laws/duet/openwave/RELEASE.md",
        ),
        "ticks": dict(
            status="pass",
            detail=f"The two-score preparation shifts by {clock['increment_per_ready']:.6f} radians per extra ready answer. The upper doublet alone has zero shift.",
            source="model/candidate_laws/duet/openwave/TICKS.md",
        ),
        "return_clock": dict(
            status="pass",
            detail=(
                f"Work gives {returning['work_log_odds_shift']:.6f}. The calibrated phase comparison "
                f"gives {returning['all']['phase_fit']['selected']:.6f} radians per ready tick. "
                "A single damped sine misses age five."
            ),
            source="model/candidate_laws/duet/openwave/RETURN_CLOCK.md",
        ),
        "clock_control": dict(
            status="pass",
            detail=(
                f"All {len(controls)} preparations give {controls[0]['phase_frequency']:.6f} "
                "radians per tick, including opposite work signs and an extra carried unit."
            ),
            source="model/candidate_laws/duet/openwave/CLOCK_CONTROL.md",
        ),
        "sectors": dict(
            status="pass",
            detail=(
                f"At the floor, {floor['doublet_threshold']} ticks in {floor['questions']} questions "
                "separate the two blocks with either error below 0.000074."
            ),
            source="model/candidate_laws/duet/openwave/SECTORS.md",
        ),
        "current": dict(
            status="pass",
            detail=(
                f"Response rank {panel['certified_rank']} with phase and {panel['work_only_rank']} "
                f"with work alone. The inferred algebra has dimension {panel['reconstructed_lie_dimensions'][-1]}."
            ),
            source="model/candidate_laws/duet/openwave/CURRENT.md",
        ),
        "rotation": dict(
            status="pass",
            detail=(
                "On the active axial ray, half, one and two turns give signs "
                + ", ".join(f"{r['phase_ratio'][0]:+.0f}" for r in winding if r["axial_projector_value"])
                + " against the matched reference."
            ),
            source="model/candidate_laws/duet/openwave/ROTATION.md",
        ),
        "field": dict(
            status="pass",
            detail=(
                "The same outward step can cost or return one unit. The next ready probabilities "
                f"at 13 are {outward[0]['next_ready_13_given_hit']:.6f} and "
                f"{outward[1]['next_ready_13_given_hit']:.6f}."
            ),
            source="model/candidate_laws/duet/openwave/FIELD.md",
        ),
    }
    for suite in (
        free_signal, energy_clock, frames, radar, travelling, remote_time,
        free_age, face_signal, velocity, echo,
    ):
        added = suite.checks()
        if checks.keys() & added.keys():
            ev.fail("duplicate Duet evidence key")
        checks.update(added)
    if checks["parameters"]["status"] != "pass":
        ev.fail(checks["parameters"]["detail"])
    checks["parameters"]["scorecard_summary"] = (
        "All declared inputs pass the provenance and forbidden-input checks."
    )
    if set(checks) != set(data["checks"]):
        ev.fail("assessment.json must name every live check")
    for key, result in checks.items():
        if "source" in result:
            ev.check_source(result["source"])
        checks[key] = {**data["checks"][key], **result}
    return {
        "schema": "oph.law_evaluation.v2",
        "candidate": cand.NAME,
        "title": data["title"],
        "summary": data["summary"],
        "parameters": cand.PARAMETERS,
        "checks": checks,
        "oph": data["oph"],
        "requirements": data["groups"],
    }


def scorecard(result: dict) -> str:
    out = [
        f"# Scorecard of {result['title']}",
        "",
        "[The law](README.md) · [Specification](SPEC.md) · [Evaluation data](EVALUATION.json) · [Assessment](assessment.json)",
        "",
        oph_section(result["oph"]),
        "",
        "## Supporting evidence",
        "",
        "<details>",
        "<summary>Duet measurements and assessments on their original domains</summary>",
        "",
        "## Duet evidence",
        "",
        result["summary"],
        "",
        "## Checks on the executable and records",
        "",
        "A passing check reproduces the result, including any null finding.",
        "",
        "| What is checked | Why OPH needs it | Result |",
        "| --- | --- | --- |",
    ]
    for c in result["checks"].values():
        detail = c.get("scorecard_summary", c["detail"])
        source = f" [Evidence]({_link(c['source'])})" if "source" in c else ""
        out.append(f"| {c['title']} | {c['why']} | {c['status'].capitalize()}. {detail}{source} |")
    for group in result["requirements"]:
        out += ["", f"## {group['title']}", "", group["intro"], ""]
        rows = group["criteria"]
        if group["id"] == "openwave":
            count = {s: sum(r["status"] == s for r in rows) for s in ev.STATUS}
            out += [
                f"{count['demonstrated']} demonstrated, {count['partial']} partial and {count['open']} open of 31. "
                "Only the OpenWave maintainers award marks.",
                "",
                "| Row | Criterion | Assessment | Expected |",
                "| --- | --- | --- | --- |",
            ]
            for r in rows:
                review = r["row_review"]
                detail, mark = "", "—"
                if review["assessed"]:
                    detail = (
                        f" {review['reading']} {review['limit']} [Evidence]({_link(review['source'])})"
                    )
                    mark = review["expected_mark"]
                out.append(
                    f"| {r['id']} | {r['title']} | **{ev.STATUS[r['status']]}**{detail} | {mark} |"
                )
            continue
        out += ["| Row | Requirement | Why OPH needs it | Assessment |", "| --- | --- | --- | --- |"]
        for r in rows:
            refs = [f"[Evidence]({_link(r['evidence'][0])})"] if r["evidence"] else []
            refs += [f"[Collider]({r['collider']})"] if "collider" in r else []
            out.append(
                f"| {r['id']} | {r['title']} | {r['why']} | "
                f"**{ev.STATUS[r['status']]}** {r['note']} {' · '.join(refs)} |"
            )
    out += [
        "",
        "`python -m model.candidate_laws.duet.evaluate_law --criterion ID` "
        "prints the requirement and the evidence of one historical row.",
        "",
        "</details>",
    ]
    return "\n".join(out) + "\n"


def outputs(result: dict) -> dict[Path, str]:
    return {
        LAW / "EVALUATION.json": json.dumps(result, indent=1, ensure_ascii=False) + "\n",
        LAW / "SCORECARD.md": scorecard(result),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--criterion", metavar="ID", help="print the requirement, grade and evidence of one row"
    )
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="regenerate EVALUATION.json and SCORECARD.md")
    mode.add_argument("--check", action="store_true", help="verify EVALUATION.json and SCORECARD.md")
    args = ap.parse_args(argv)
    if args.criterion and (args.write or args.check):
        ap.error("--criterion prints one row; --write and --check cover the whole scorecard")
    result = evaluate()
    if args.write or args.check:
        stale = []
        for path, text in outputs(result).items():
            if args.write:
                path.write_text(text, encoding="utf-8")
                print("wrote", path.relative_to(ROOT))
            elif not path.is_file() or path.read_text(encoding="utf-8") != text:
                stale.append(str(path.relative_to(ROOT)))
        if stale:
            print(
                "stale evaluation files: "
                + ", ".join(stale)
                + "; run python -m model.candidate_laws.duet.evaluate_law --write"
            )
            return 1
        if args.check:
            print("evaluation files are current")
        return 0
    if args.criterion:
        rows = {r["id"].casefold(): r for g in result["requirements"] for r in g["criteria"]}
        rows.update(
            {
                k.casefold(): {
                    **c,
                    "id": k,
                    "requires": c["why"],
                    "note": c["detail"],
                    "evidence": [c.get("source", "")],
                }
                for k, c in result["checks"].items()
            }
        )
        row = rows.get(args.criterion.casefold()) or ap.error(f"unknown criterion {args.criterion!r}")
        print(
            row["id"],
            row["title"],
            row["requires"],
            f"{ev.STATUS.get(row['status'], row['status'].capitalize())} · {row['note']}",
            *(f"  {source}" for source in row["evidence"] if source),
            sep="\n",
        )
        return 0
    print(scorecard(result), end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
