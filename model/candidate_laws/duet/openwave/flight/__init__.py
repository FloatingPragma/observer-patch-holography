"""Phase transport and payment balance at the same free cancellation."""


def checks():
    from . import balance, bills, matched, order, outgoing, read, residue
    from . import compass, polarization, trigger, trigger_records
    from . import decode, funded, race, retry

    if not __debug__:
        raise RuntimeError("Run with assertions enabled")

    contact = bills.verify()
    mirrored = matched.verify()
    free = read.verify()
    settled = residue.verify()
    paid = balance.verify()
    control = order.verify()
    turns = outgoing.verify()
    census = trigger.verify()
    actual = trigger_records.verify()
    panel = polarization.verify()
    placement = compass.verify()
    calibrated = funded.verify()
    active = retry.collect()
    competition = race.verify()
    reading = decode.verify(calibrated, competition)
    assert calibrated["trials"] == active["trials"] == 96
    assert active["max_error"] < 2e-12
    assert reading["singular"][-1] > 0.000270
    gap = competition["probabilities"]["winner"]["None"]["tag03"] - 0.5
    assert placement["contacts"] == 30 and placement["errors"] == 0
    assert placement["triggers"] == actual["triggers"]
    assert actual["reported"] == paid["reported"]
    assert actual["future"] == paid["totals"]["future"]
    assert actual["stable_paid"] + actual["active_paid"] == actual["future"]
    assert census["trigger_count"] == len(census["triggers"])
    assert panel["singular"][-1] > 0.0042
    assert panel["control_share"] > 0.54
    assert free["sha256"] == paid["launch"]
    assert settled["settled_work"] == balance.FLOOR
    assert free["angle"] == mirrored["unit_angle"]
    assert free["releases"] == paid["label_hits"] == paid["reported"]
    assert len(free["detectors"]) == 20
    assert set(paid["paths"]) == {"-".join(map(str, path)) for path in settled["paths"]}
    assert control["groups"] == {"unordered": 5, "past": 0, "future": 0}
    assert control["settled"] == balance.FLOOR
    assert control["early"]["E"] != control["late"]["E"]
    assert turns["replays"]["short"]["paid"] == 20
    assert turns["replays"]["retraced"]["paid"] == 0
    assert paid["sample_hits"]["sample_max_error_hit"] < paid["label_hits"]
    assert abs(paid["free"]["log_likelihood"] - free["free"]["log_likelihood"]) < 1e-9

    def tested(page, detail):
        return dict(
            status="pass",
            detail=detail,
            source="model/candidate_laws/duet/openwave/flight/" + page + ".md",
        )

    return {
        "phase_from_bills": tested(
            "BILLS",
            f"Signed changes of price and load reproduce the quantum action on both hands. All {contact['indices']:,} branch indices agree on thirteen comparisons. The bills still require the classical field rule.",
        ),
        "phase_beyond_crossing": tested(
            "MATCHED",
            f"On {mirrored['matched_pairs']} paired calculations with matching prices and readiness, reversing both signs changes the contrast at 2. Combining tags 0 and 3 erases the difference.",
        ),
        "phase_in_flight": tested(
            "FREE",
            f"On {free['releases']} free releases the whole journey beats the final contact alone by {free['free']['controls']['final_only']['gain']:.2f} nats. A fitted count-only response comes close on the actual tags.",
        ),
        "terminal_residue": tested(
            "RESIDUE",
            f"The {settled['stable_count']} stable trails all cost five. Two contacts starting at 0 predict the contact at 13 on all {paid['reported']} settled releases.",
        ),
        "remaining_work": tested(
            "BALANCE",
            f"With the two-unit calibration the recorded bills predict all {paid['label_hits']} sums outside the meeting’s causal past. In {paid['positive']['future']} histories observers receive {paid['totals']['future']} units in its future. At 16 draws per phase the contrast reader gets {paid['sample_hits']['sample_max_error_hit']} sums right.",
        ),
        "order_of_payment": tested(
            "ORDER",
            f"Across {control['local_lists']} identical local lists, a five-unit payment at 7 has no agreed order with the meeting. The edge cost immediately after the meeting can be five or ten in replay.",
        ),
        "two_listener_work": tested(
            "OUTGOING",
            f"Both 7 and 16 see two releases on face 11 in each of {turns['closures']['forward']['orders']} productive orders after two forward circuits. Retracing pays zero with the same meeting refund.",
        ),
        "stable_meetings": tested(
            "TRIGGER",
            f"Of {census['stable_count']} reachable stable contact records, exactly {census['trigger_count']} activate one payment. The meeting edge is blank and its ends are equally far from 0 in contact steps. Moving the opening from 13 to 3 breaks this test.",
        ),
        "prior_releases": tested(
            "RECORDS",
            f"In {actual['stable']} of {actual['reported']} free trials no face could already pay. These produced {actual['stable_paid']} units after cancellation. The other trials produced {actual['active_paid']}. Holding the pair in place gives a total between {actual['without_strict'][0]} and {actual['without_strict'][1]}.",
        ),
        "payment_polarization": tested(
            "POLARIZATION",
            f"Three conditional payment probabilities recover the internal polarization and predict {len(panel['cases'])} held readings. At fixed exposure the share of fresh wins stays one half. Changing one spectator gives {panel['control_share']:.5f}.",
        ),
        "payment_map": tested(
            "COMPASS",
            f"The names on {placement['records']['payments']} payments reconstruct all {placement['contacts']} contacts. With the meeting refund and prior stability, the map predicts whether a face pays on all {placement['tested']} further eligible releases.",
        ),
        "funded_preparation": tested(
            "RETRY",
            f"With supplied offers all {active['trials']} detector distributions agree with the selected arrivals. Every wait and outcome is retained. Each required offer succeeds with probability at least {active['minimum_ready_pair']:.5f}.",
        ),
        "first_tick_payment": tested(
            "LOCAL",
            "In three placements the chance of a two-half payment to 4 changes by more than .00088 between terminal tag classes. Both first questions and first ticks distinguish them.",
        ),
        "eventual_share": tested(
            "RACE",
            f"With equal outer prices, free continuations shift the eventual face 7 share by {gap:.2e} between terminal tags. The shift vanishes on disabling the quiet turns at 3.",
        ),
        "one_home_orientation": tested(
            "DECODE",
            f"Three first-tick rates at 4 recover the internal polarization and predict {3*len(reading['results'])} held rates. A bit at cancellation explains the full response.",
        ),
    }
