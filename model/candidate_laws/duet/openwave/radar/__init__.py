"""Tests of visits, electric work and elapsed time on Duet L0."""


def checks():
    from . import bridge, forced, paired, phase, response, visits, volume, width
    from . import echo_phase, power, race
    from . import cone, endpoint, reciprocal
    from . import memory, one_tick, spending
    from . import admission, front, offset, through, transit
    from . import bill, bill_archive, relative
    from . import concave, erasure, neutral
    from . import attenuation, pair_phase, partition, polarity, sharp
    from . import forward, gradient_echo, reward
    from . import pair_lock
    from . import coincidence, cycle, interference, restore, retraces, split
    from . import directions, incidences, registration, tetrahedron, vector
    from . import conjugate_check, joint_sign, kick
    from . import after_pair
    from . import emission, floor_pair, signal_bound, timed_pair, timing_bound
    from . import free_inputs, payment_rank, payment_reader
    from . import matched_order, order_clock
    from . import displaced, two_bits, unused_ticks
    from . import blind_clock, competing, sector_read, threshold_probe
    from . import outside_order, flight_legs, settled_words, far_face, far_ports, far_order

    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    proof = forced.verify()
    v = visits.verify()
    b = bridge.verify()
    p = paired.verify()["pooled"]
    t = response.verify()
    w = width.verify()["cases"]
    rates = volume.verify()["cases"]
    signs = phase.verify()
    charge = power.verify()
    moves = race.verify()
    echo = echo_phase.verify()
    clocks = endpoint.verify()
    returns = cone.verify(clocks, proof["neighbours"])
    remote = reciprocal.verify()
    repeated = memory.verify()
    tick = one_tick.verify()
    price = spending.verify()["visits"]["5"]
    mobile = transit.verify()
    phase_path = through.verify()["1"]
    cost = admission.verify()["4"]["repeat_minus_reverse_cost"]
    edge = front.verify()["rows"][-1]
    direction = offset.verify()["rows"][1]
    calibrated = bill.verify()
    pair = calibrated["cases"][0]["clock"]
    archive = bill_archive.verify()
    double, vacancy = relative.verify()
    growth = neutral.verify([double, vacancy])
    clear = erasure.verify()
    radial = concave.verify()
    logarithm = attenuation.verify()
    launch = polarity.verify()
    readings = launch[0]["panels"]
    released = sharp.verify(launch)
    joint = pair_phase.verify()["rows"]
    allocation = partition.verify()
    fresh = forward.verify()["prediction"]
    echo_test = gradient_echo.verify()
    earned = reward.verify()
    halves = pair_lock.verify()
    banks = restore.verify()["banks"]
    cycle_bound = cycle.verify()
    split_test = split.verify()
    rotations = interference.verify()["panels"]
    paths = retraces.verify()["panels"]
    window = coincidence.verify()
    faces = tetrahedron.verify()
    free_map = registration.verify()
    local = incidences.verify(free_map)
    assert faces["tetrahedron"] == local["minority"] == free_map["minority"]
    angular = directions.verify()["panels"]["-1"]
    torque = vector.verify()
    hidden = conjugate_check.verify()
    retained = after_pair.verify()
    floor = floor_pair.verify()
    outgoing = emission.verify()
    passive = signal_bound.verify()
    timing = timed_pair.verify()["results"]
    assert sum(timing_bound.verify().values()) == 631
    inversion = payment_reader.verify()
    reader_rank = payment_rank.verify()
    estimates = free_inputs.verify()
    matched = matched_order.verify()
    stopped = order_clock.verify()
    withheld = unused_ticks.verify()
    bits = two_bits.verify()
    probe = displaced.verify()
    blind = blind_clock.verify()
    first_work = sector_read.verify()
    threshold = threshold_probe.verify()
    gates = competing.verify()
    held = withheld["scores"][3]
    outsider = outside_order.verify()["tests"]["5"]
    legs = flight_legs.verify()
    words = settled_words.verify()
    distant_face = far_face.verify()
    full_pile = far_ports.verify()
    directional = far_order.verify()
    pair_response = joint_sign.verify()
    displacement = kick.verify()["new"]["horizons"]
    location = remote["location"]
    observed = returns["archive"]
    assert observed["trials"] == t["count"] == len(clocks["rows"])
    assert observed["far"]["visited"] == 157
    assert returns["static"]["visit"] == "2/7"
    assert min(returns["first_scaled_by_1e17"].values()) > 1
    assert echo["held"] == 16 and charge["split"]["residual"] > 7e-8
    assert moves["matched_controls"] == 8 and moves["blocked_arms"] == 4
    a = signs["cases"]["perpendicular+"]
    b_phase = signs["cases"]["perpendicular-"]
    assert abs(a["observed"][0] - b_phase["observed"][0]) > 0.006
    assert proof["uncompressed_sha256"] == v["uncompressed_sha256"]
    assert proof["reports"] == v["reports"]
    assert proof["distinct_witnesses"] == b["witness_count"]
    assert p["payments"] == t["stays"] + t["count"]
    assert p["returns"] == t["count"]
    assert p["ticks"]["home"] <= t["ticks"]
    assert t["emitter_only"] > 5 and t["given_stays"] > 5
    assert p["additional"]["at"] >= 0.01 > p["additional"]["next"]
    assert w[0]["K"] < 0.75 < w[1]["K"]
    assert all(c["marks"] == 0 for c in w[2:])
    for key in ("first", "last", "raw", "weighted"):
        result = v[key]
        assert result["correct"] == 30 and result["spurious"] == 0
        assert result["directions"]["modes"] == 3
    assert v["independent"]["correct"] == 0

    def checked(page, detail):
        return dict(
            status="pass",
            detail=detail,
            source="model/candidate_laws/duet/openwave/radar/" + page + ".md",
        )

    return {
        "blind_clock": checked(
            "BLIND_CLOCK",
            f"A clock at 8 alone answers {blind['hits']} of {blind['trials']} late queries correctly under controlled repetitions with every phase and work answer hidden. On the earlier free releases the best combined price, clock and work reader through the first departure answers {first_work['both']} of 1,024 correctly.",
        ),
        "threshold_probe": checked(
            "THRESHOLD_PROBE",
            f"A probe with no spare reserve at 13 spends the transferable unit of a cancellation at 0 and 1. Its mean first step takes {int(threshold['mean'][0]):,} to {int(threshold['mean'][1])+1:,} local questions rounded outward. The refund clock recovers the partner's {threshold['work']:.1f} unit share.",
        ),
        "competing": checked(
            "COMPETING",
            f"At their 64th shared face question, receivers 11 and 14 each have probability above {int(gates['lower']*100000)/100000:.5f} of storing a unit. One pair cannot fund both at once. A second pair admits the joint reading.",
        ),
        "displaced": checked(
            "DISPLACED",
            f"Home 8 reads the requested bit correctly on {probe['hits']} of {probe['trials']} free releases after a controlled preparation. Both meeting answers are hidden. The mean is bounded below by 77.37% including failures. Across the choice, three classical symbols with shared randomness suffice and two cannot exceed 75%.",
        ),
        "two_bits": checked(
            "TWO_BITS",
            f"With equal contact counts, home 3 reads a bit chosen after transport correctly {bits['hits']} times in {bits['trials']} trials. The one-bit bound is 75%. With free shared randomness three symbols reproduce the raw probabilities and one bit suffices for all later passive reports.",
        ),
        "unused_ticks": checked(
            "UNUSED_TICKS",
            f"Across {withheld['selected']} returns the held-out setting gives {held['local']} sender ticks and {held['relay']} relay ticks. Mean excess after local price calibration is exactly zero under the free lottery. The measured relative exposure interval is {held['gain95']} at 95%.",
        ),
        "outside_order": checked(
            "OUTSIDE_ORDER",
            f"Home 8 sees a hit in five questions with probability below {outsider['grouped_upper']} or above {outsider['interchanged_lower']}. The 26 earlier copies tied.",
        ),
        "flight_legs": checked(
            "FLIGHT_LEGS",
            f"Of {legs['triples']} isolated three-transfer comparisons, {legs['excluded']} contradict positive travel times with constant periods. On indefinite continuation even uniformly bounded period changes cannot make each payment a flight.",
        ),
        "settled_words": checked(
            "SETTLED_WORDS",
            f"Each of {words['placements']} reserve placements has the same limiting frequency for all {words['patterns']} hidden patterns. Consecutive reports have a unique limiting law within each pattern.",
        ),
        "far_face": checked(
            "FAR_FACE",
            f"Across the opposite face, 12 and 13 can recover the three slow or fast labels from successive balance reports. Only {distant_face['archive']['3'][3]} eligible comparisons after the local start signal occurred at face 6 in the archive.",
        ),
        "far_ports": checked(
            "FAR_PORTS",
            f"Either 12 or 13 can identify all eight patterns from its own reserve offers and payments. The smallest certified gap between probability boxes at 12 is {full_pile['receivers']['12']['gap']:.3g}.",
        ),
        "far_order": checked(
            "FAR_ORDER",
            f"For a lone slow response at 3, the probability of 11 out and 13 back at 12 exceeds the reverse by {directional['native']['odd'][0]}. The calculated difference changes sign on reversing the ready phase.",
        ),
        "matched_order": checked(
            "MATCHED_ORDER",
            f"Changing hold order at fixed prices and equal admission odds changes the phase miss at 3 from zero to {matched['arms']['1']['half']['zero']:.6f} on the positive opening with the undo setting. With the setting and every tag hidden, 1 can distinguish the orders with either error below {max(matched['errors']['first']):.4f} on 16,000 controlled copies.",
        ),
        "order_clock": checked(
            "ORDER_CLOCK",
            f"On two sets of 13 native copies with the undo setting, observer 3 identified the slower sector {stopped['counts'][0]} and {stopped['counts'][1]} times from its later prices and replies. Both arms paid on 12 first questions.",
        ),
        "floor_pair": checked(
            "FLOOR_PAIR",
            f"On more than {100*floor['detour_lower']:.2f}% of free releases both units become available from a floor encounter. Observers 11 and 12 hold one unit each on a limiting fraction 1/{floor['placements']} of opposite-face questions.",
        ),
        "emission_angles": checked(
            "EMISSION",
            f"The first two funded sender-ready directions are crossed with probability {outgoing['opposite']:.2f}. Their interpretation as opposite depends on the angular chart.",
        ),
        "passive_decision": checked(
            "SIGNAL_BOUND",
            f"With equal priors and hidden signed trail the best passive success probability for the controlled two-route comparison is {passive['joint']['blind_success']:.6f}. Two price-corrected clocks approach the bound.",
        ),
        "payment_timing": checked(
            "TIMED_PAIR",
            f"Balancing equal instead of different upper inputs raises first payment probability by {timing['first']['delta']:.6f} and mean face ticks at 1 by {timing['ticks']['delta']:.6f}.",
        ),
        "payment_moments": checked(
            "PAYMENT_READER",
            f"At exact probability resolution the face readings determine {reader_rank['rank']} polarization moments. Three unused preparations give nine checks. Inverse error gain is about {inversion['gains']:.0f}.",
        ),
        "free_inputs": checked(
            "FREE_INPUTS",
            f"From 144 archived releases the unrestricted correlation fit has mean squared error {estimates['scores']['linear'][2]:.4f} on 192 later pairs, against {estimates['scores']['product'][2]:.4f} for the fitted product.",
        ),
        "late_opposition": checked(
            "AFTER_PAIR",
            f"With both terminal tags hidden, the disagreement of two late clock classifications lies within .0008 of {retained['arms']['opposite']['late']['different']:.6f} or {retained['arms']['common']['late']['different']:.6f} on the two balanced preparations. Two neutral receipts also carry the comparison.",
        ),
        "hidden_response": checked(
            "CONJUGATES",
            f"With all signs and settings hidden, the reader identifies {hidden['correct']} of {hidden['pairs']} fresh launch signs. The joint evidence factor against a shared turn convention is {hidden['factor']:.2f}.",
        ),
        "joint_detector": checked(
            "JOINT_SIGN",
            f"At identical individual detector rates the disagreement is {pair_response['different'][0][1]:.6f} for opposite responses and .271416 for the balanced common control. Independent choices with a shared bias reach at most {pair_response['independent_upper']:.6f} to six decimals.",
        ),
        "first_kick": checked(
            "KICK",
            f"After a randomized first move versus hold the mean displacement contrast in 192 later releases falls from {displacement['4']['response']:.3f} at four ready ticks to {displacement['64']['response']:.3f} at 64. All stopped trials remain in the count.",
        ),
        "free_registration": checked(
            "REGISTRATION",
            f"One of 60 assignments selected on 96 paired releases leads on the next 48 by {free_map['next']['best_gap']:.3f} log units. With new names, one common sender and the inferred mark recover all twenty matches. Two single-contact changes outside that family fit the combined tags better.",
        ),
        "incident_turns": checked(
            "INCIDENCES",
            f"Three controlled settings identify {local['assigned']} incident turns without assuming equality across an edge. Both ends agree on all thirty. The readings predict {local['held']} withheld probabilities, with a minimum decoding gap of {local['minimum_gap']:.5f}.",
        ),
        "orientation_mark": checked(
            "TETRAHEDRON",
            f"The marked homes {', '.join(map(str, faces['tetrahedron']))} distinguish the oriented contact graph from its reflection. The inferred local parity at 5 predicts all eighteen held responses to the contact with 15.",
        ),
        "directional_admission": checked(
            "DIRECTIONS",
            f"The vacancy's polarization leaves its route probabilities unchanged. Selecting a later probe movement changes the share through 4 from {angular['selected'][1]:.6f} to {angular['opposite'][1]:.6f} on reversing the polarization. A hold gives the same selection.",
        ),
        "triplet_rotation": checked(
            "VECTOR",
            f"A real rotation by {torque['calibrated']:.6f} radians reproduces the transverse comparison. With a longitudinal reference the two phase shifts sum to {torque['native_sum']:.6f} radians for the double against zero for every pure axial rotation.",
        ),
        "clock_coincidence": checked(
            "COINCIDENCE",
            f"With 22 trips and both window tick counts fixed, three contrasts predict ten more at a step of {window['step']:.6f} radians per shifted coincidence. The shortest comparison changes the phase by {window['short_angle']:.6f} radians.",
        ),
        "conditional_restoration": checked(
            "RESTORE",
            f"At price 3.5, {sum(row['words'] for row in banks)} words certify that selected histories approach every block unitary on the five levels. With only the axial port the filter imbalance grows.",
        ),
        "cycle_yield": checked(
            "CYCLE",
            f"The best projective overlap with the axis cycle through seven signed pulses is {cycle_bound['overlap'][-1]:.6f}. Success probability tends to zero at perfect full-hand fidelity, even after pooling histories.",
        ),
        "fixed_split": checked(
            "SPLIT",
            f"Reversing two blocks of paid retraces changes tag 4 by {split_test['contrast']:.6f} for the double and the opposite for the vacancy. Adding a hold before each leg erases the difference. A fixed conserved doublet split fails.",
        ),
        "internal_interference": checked(
            "INTERFERENCE",
            f"On repeated offers the phase at 1 differs from a sign reversal by {rotations[0]['phase_error']:.6f} radian, then from a return by {rotations[1]['phase_error']:.6f}. The rotations are internal.",
        ),
        "moving_interference": checked(
            "RETRACES",
            f"After {paths[0]['trips']} retraces the phase contrast changes from {paths[0]['ab'][1]:+.6f} to {paths[0]['ba'][1]:+.6f}. On repeating twice the fixed-reference prediction misses by {paths[1]['residual']:.6g}. Returning tags restore the prediction.",
        ),
        "unlabelled_split": checked(
            "PAIR_LOCK",
            f"The joint wait probability is {halves['pooled']['table']['pooled']['rate']:.7f} against {halves['pooled']['table']['half']['rate']:.7f} for a fixed half split. Under common increasing costs the exact minimum forces whole routes. The conditional sample bounds the half fraction above by {halves['pooled']['upper']:.3f}.",
        ),
        "fractional_pair": checked(
            "PAIR_LOCK",
            f"Two gate readings select the correct recombination in {halves['words']} settings. A common price can allow adjacent halves while binding them to the same contact. With distinct half prices the control clears all {halves['separated']['completed']} contacts after separating the halves.",
        ),
        "fresh_direction": checked(
            "FORWARD",
            f"Pooling fresh paths, the two signs’ next-ready probabilities differ by {fresh['ready_gap']:.9f}. Third move and hold probabilities shift equally by {fresh['move_gap']:.4g} per opening.",
        ),
        "oblique_refund": checked(
            "GRADIENT_ECHO",
            f"Local clocks and holds predict {echo_test['held']} entries and {echo_test['short_held']} short tests. Two oblique returns resolve a {echo_test['perturbation']} radian relative phase reversed on the way back. An axial return misses it.",
        ),
        "owner_score": checked(
            "REWARD",
            f"Two clock scores predict {earned['funding_checks']} spending limits. The total score gains {earned['loop_gain']:.5f} on a closed loop with no net reserve change. The same forecast loses to a fair guess of the payer at unequal funded prices.",
        ),
        "local_energy_split": checked(
            "PARTITION",
            f"From {allocation['measurements']} clock bills the additive prices predict {allocation['withheld']} more. On the half-unit grid {allocation['allocations']:,} allocations preserve every home’s inventory changes. Even edge costs leave three. A real half transfer changes both replies.",
        ),
        "terminal_clock": checked(
            "POLARITY",
            f"The terminal contrasts give {readings[0]['phase']:.7f} and {readings[1]['phase']:.7f} radians per ready tick for either sign. The difference agrees with the log change {launch[0]['gain']:.7f} at 19, also seen with no contrast.",
        ),
        "sharp_cancellation": checked(
            "SHARP",
            f"After a first hold the sharp signs give {released[0]['frequency']:.7f} and {released[1]['frequency']:.7f} radians per ready tick at cancellation. Pooling the answers gives {released[0]['question']:.7f} per question. An axial hold alone gives zero signal.",
        ),
        "joint_writer_phase": checked(
            "PAIR_PHASE",
            f"Opposite work responses on two visits. The joint orientation is positive in {len(joint)} panels and reverses if only the negative sign’s writer phase reverses.",
        ),
        "logarithmic_range": checked(
            "ATTENUATION",
            f"All common positive mixtures of log discounts give a strength ratio above {logarithm['lower_bound']}. The second work would be below {logarithm['held_upper']} against 1/12. Fitting an offset with four weights can reproduce all four intervals.",
        ),
        "neutral_power": checked(
            "NEUTRAL",
            f"Five neutral readings give power {growth['exponent']:.6f} in a power family. A third lap gives {growth['third'][1]:.6f} against {growth['rival']:.6f} for a rival that agrees on the first two.",
        ),
        "unit_erasure": checked(
            "NULL",
            f"After a neutral correction the two bias readings agree at positive credit. The move and hold ratio saturates the unit bound for both probes. The upper limits on residual work in conditional draws are {clear['resolution'][0]['upper']:.3f} and {clear['resolution'][1]['upper']:.3f}.",
        ),
        "concave_range": checked(
            "CONCAVE",
            f"All increasing concave scores of neutral first arrival fail a common inverse-range strength for the {len(radial['work'])} work contrasts. A transform of the mean fitted to the field passes.",
        ),
        "relative_mixture": checked(
            "RELATIVE",
            f"The two absolute receiver products agree across one and two laps. Equal effective half and three-half responses match both directional ratios but give a product ratio of {double['mixture']['alternative']:.7f} instead of one.",
        ),
        "relative_charge": checked(
            "RELATIVE",
            f"Two neutral payments calibrate the signed response without supplying a price slope. The two path ratios {double['D']:.6f} and {vacancy['D']:.6f} give +1 and −1. The conditional samples exclude half responses on both releases.",
        ),
        "sealed_release": checked(
            "RELATIVE",
            f"Reversing the writer at 14 preserves all three first movement probabilities at 5. A single circuit gives the predicted ratio {double['one_lap']['D']:.6f}. Accepted holds on the second question match the onward contrast.",
        ),
        "odd_bill": checked(
            "BILL",
            f"With a common signed bill the move and hold clock comparison misses it by at most {calibrated['width']:.6f} units, below one. The larger turn control crosses one. All 20 conditional samples identify the bill at simultaneous 99% coverage.",
        ),
        "face_clock": checked(
            "BILL",
            f"Equal energy on every edge permits a release of three units or zero. Five probing contacts predict both. With every refusal and recipient on face 5, the next ready probability at 15 shifts from {pair['first']:.9f} to {pair['second']:.9f}.",
        ),
        "bill_resolution": checked(
            "BILL_ARCHIVE",
            f"All {len(archive['flight'])} flight groups admit more than one bill. In the native release records the two estimates round correctly and each leaves three possibilities under the exploratory test.",
        ),
        "transit_clock": checked(
            "TRANSIT",
            f"At every stop the moving sign has the same .0625 phase magnitude. The two orders of a local question and a crossing give each debit and refund. Single questions predict {mobile['held']} joint entries. A subsequent move and hold have equal admission.",
        ),
        "transmitted_phase": checked(
            "THROUGH",
            f"An unreported question at 0 changes a reading two transfers later. Two contrasts predict {len(phase_path['held'])} withheld contrasts per sign with the stationary calibration. Erasing the transmitted phase removes the effect.",
        ),
        "quiet_admission": checked(
            "ADMISSION",
            f"Two quiet turns after departure change the mean seam cost on 6's next tick by {cost:.8f}. Accepted holds track the change in return probability. The axial control is null.",
        ),
        "neutral_front": checked(
            "FRONT",
            f"The earliest round trip on successive holder clocks takes two ticks per contact. At home {edge['home']} the first possible count is {edge['ticks']} and the minimum separating work at that distance is {edge['work']}.",
        ),
        "separation_offset": checked(
            "OFFSET",
            f"At {direction['home']} the same {direction['ticks']} ticks as at 2 require {direction['minimum_work']} units of separating work against a prediction of {direction['predicted_work']}. The shell minimum loses the opening direction.",
        ),
        "randomized_clock_price": checked(
            "SPENDING",
            f"After a half payment, 2 answers ready with probability {float(price['paid']):.6f} against {float(price['blocked']):.6f} when the reverse offer is blocked. The logarithmic ratio calibrates the triplet gap at one work unit.",
        ),
        "payment_memory": checked(
            "MEMORY",
            f"The same last payment and directed counts give next-port shares {float(repeated['held']['252']['observed']):.8f} and {float(repeated['held']['522']['observed']):.8f}. Repeated returns force at least nine coordinates for a fixed linear predictor.",
        ),
        "payment_balance": checked(
            "MEMORY",
            "Four backtracks suffice to violate a positivity test for equilibrium reversible memory. Suppressing the readiness phase restores positivity on the same test.",
        ),
        "one_tick": checked(
            "ONE_TICK",
            f"Twelve path probabilities give {float(tick['short']['step'])} radians per ready answer. One-answer tables independently predict all 81 entries for ready, wait, ready. No independent rest energy enters the test.",
        ),
        "locate_clock": checked(
            "LOCATE",
            f"Three same-port probabilities at 0 distinguish {len(location['templates'])} locations even with an error of 0.000029 each. An independent gate predicts the mean times by launch port to within {location['clock_error']:.6f} ticks.",
        ),
        "ordered_reversal": checked(
            "REVERSAL",
            "With the lower clock at 2 the conditional probability for 1 then 4 differs from the reverse by −1.682 × 10⁻¹¹. Moving it to 15 reverses the difference. Every link still has zero stationary current.",
        ),
        "clock_memory": checked(
            "THERMAL",
            "Two counts at 0 and the ordered return probabilities violate the independent gate identity at four separations. For a clock at 2 the residual on a return through 1 after launch through 1 is −3.189 × 10⁻⁸ ticks.",
        ),
        "forced_contacts": checked(
            "FORCED",
            f"With at most three neighbours, {b['witness_count']} reports from the first {proof['first_full_closure']} returns to 5 force the map. It predicts {b['angular_pairs']} angular cosines in the pulse chart and {b['matched_bills']} mean signed bills on six prescribed routes. A single writing gives 1 against 19/30.",
        ),
        "paired_visits": checked(
            "VISITS",
            f"Both halves of the {v['reports']} reports recover every link. The weighted response selects three modes and predicts mean work with RMS error {v['weighted']['work_rms']:.5f} before thresholding. Independent visits at the same marginal rates recover no links.",
        ),
        "paired_delay": checked(
            "PAIRED",
            f"With the whole stay assigned to local service, the one-sided 99% upper bound is {p['additional']['maximum']} extra sender ticks in {p['payments']} payments. Travel within stays remains possible.",
        ),
        "return_response": checked(
            "RESPONSE",
            f"Of {t['count']} circuits, {t['zeros'][0]} return before the first ready answer. Duet predicts {t['zeros'][1]:.2f} in expectation and two equal stages with the same mean predict {t['zeros'][2]:.2f}. Sender counts alone give log likelihood ratio {t['emitter_only']:.2f}.",
        ),
        "pair_width": checked(
            "WIDTH",
            f"With shared ready marks and payments, the radial coefficient of centred spread changes from {w[0]['K']:.6f} to {w[1]['K']:.6f} between one and two links. No shared ready mark exists at three links.",
        ),
        "motion_clocks": checked(
            "VOLUME",
            f"On {len(rates)} funded preparations, 20 directional determinants predict every one-end clock probability. The normalized volume at 5 in AA is {rates['AA']['volume'][5]:.6f} relative to 13 despite equal clock rates. Moving only the written work leaves these readings unchanged.",
        ),
        "motion_phase": checked(
            "PHASE",
            f"With all 60 first-payment probabilities matched, the chance of two successful transfers can differ by {signs['return_test']['excess']:.6f}. In a separate phase test, two settings at 5–15 predict the contrast at 5–1, {a['observed'][0]:.6f} versus {b_phase['observed'][0]:.6f}.",
        ),
        "second_transfer": checked(
            "RACE",
            f"Two movement probabilities recover the local rates on 32 funded contacts. Four onward comparisons are blocked. All {moves['matched_controls']} blank controls with shifted launch prices reproduce the movement readings.",
        ),
        "return_work": checked(
            "POWER",
            f"Across {len(charge['cases'])} preparations, six return probabilities give the prior edge work of 0, 1 or 4 units. Fifteen probabilities distinguish a fixed half signal from a mixture of blank and whole signals with the same apparent work.",
        ),
        "echo_phase": checked(
            "ECHO_PHASE",
            f"Three return probabilities and the probe sign predict the signed deposit. With an angle calibrated at 9–18 this predicts all {echo['held']} withheld phase contrasts at 0–1. A different preparation reverses the contrast at unchanged timing.",
        ),
        "directional_return": checked(
            "CONE",
            f"On {observed['trials']} returns the opposite direction test remains unresolved. Two steps away, 46/76 inward turns and 46/120 other turns lead to the selected port.",
        ),
        "first_mark_direction": checked(
            "PORT",
            f"Timing alone gives identical distributions. The opposite home's first direction shifts a particular return port by {returns['first_scaled_by_1e17']['ready']:.5f} times 10⁻¹⁷ at the next ready tick and 1/70 with no deadline.",
        ),
    }
