"""Phase transport and payment balance at the same free cancellation."""


def checks():
    from . import balance, bills, matched, order, outgoing, read, residue

    if not __debug__:
        raise RuntimeError("Run with assertions enabled")

    contact = bills.verify()
    mirrored = matched.verify()
    free = read.verify()
    settled = residue.verify()
    paid = balance.verify()
    control = order.verify()
    turns = outgoing.verify()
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
    }
