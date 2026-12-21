"""Reading a sequence of free face releases after cancellation."""


def verify():
    from . import draw, fork, mirror, native, probe, rates, trail, trigger

    if not __debug__:
        raise RuntimeError("Enable assertions")
    short = trail.verify()["structural"]["short_flow_words_after_each_release"]
    assert short[-2:] == [720, 0]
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
        launch=clocks["any_tags"],
        control=control["questions"],
        arrivals=counts["arrival"],
        ordinary=full,
        first=main,
        clean=theory["priced"]["no_transfer"][-1],
        fork=timing,
        angle=angles["+1 all"]["relative_angle"] - angles["-1 all"]["relative_angle"],
    )
