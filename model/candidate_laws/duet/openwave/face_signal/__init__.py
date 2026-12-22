"""Reading a sequence of free face releases after cancellation."""


def checks():
    """Read the transfers seen by two collectors on their own questions."""
    from . import available

    results = available.verify()
    assert len(results) == 28
    for seed, word, attempts, total in results:
        assert len(word) <= attempts <= total
        _, run, alternate, _, flag, condition, control = seed
        if run == 17:
            assert word == (
                "1110" if (not alternate and condition) or control else "1000"
            )
        else:
            assert run == 38
            assert word == (
                "111111110" if not alternate or (flag and not control) else "000000000"
            )
    source = "model/candidate_laws/duet/openwave/face_signal/AVAILABLE.md"
    return {
        "recoverable_work": dict(
            status="pass",
            source=source,
            detail=(
                "A returning probe unlocks the maximum four units on a stable seven-edge record. "
                "Home 6 collects eight halves, then an empty request. Repayment and reversal "
                "restore the ledger and travelling upper ray."
            ),
        ),
        "outside_collection": dict(
            status="pass",
            source=source,
            detail=(
                "On a blank link home 19 receives three halves for either source sign and one "
                "for an equal release elsewhere. A supplied unit reproduces its collection law."
            ),
        ),
    }


def verify():
    from . import (
        archive,
        draw,
        fork,
        gauss,
        mirror,
        native,
        probe,
        rates,
        source,
        trail,
        trigger,
    )

    if not __debug__:
        raise RuntimeError("Enable assertions")
    short = trail.verify()["structural"]["short_flow_words_after_each_release"]
    assert short[-2:] == [720, 0]
    archived = archive.verify()
    current = source.verify()
    field = gauss.verify()
    assert current["held_out_sums"] == archived["count"]
    assert all(p["transverse_times120"] == 128 for p in field["panels"])
    clocks = trigger.verify()
    control = mirror.verify()
    timing = fork.verify()["timing"]
    angles = probe.verify()["double"]["panels"]
    theory = rates.verify()
    full = native.verify()["arms"]
    counts = draw.verify()
    main = counts["pooled"]
    for k, name in [(3, "at_least_two"), (4, "three")]:
        lo, hi = theory["bounds"]["depth"][k]
        a, b = main[name]
        assert lo < a < b < hi
    for arm, s in (("L", 1), ("R", -1)):
        for batch, bounds in (
            (full[arm], clocks["any_tags"]),
            (counts["arrival"][arm], clocks),
        ):
            for quantity, unit in (
                ("question_gap", "questions"),
                ("tick_gap", "ticks"),
            ):
                lo, hi = bounds[unit]
                assert lo < s * batch[quantity]["mean"] < hi
    return dict(
        short=short,
        current=current,
        recorded=archived["both_known"],
        launch=clocks["any_tags"],
        control=control["questions"],
        arrivals=counts["arrival"],
        ordinary=full,
        first=main,
        clean=theory["priced"]["no_transfer"][-1],
        fork=timing,
        angle=angles["+1 all"]["relative_angle"] - angles["-1 all"]["relative_angle"],
    )
