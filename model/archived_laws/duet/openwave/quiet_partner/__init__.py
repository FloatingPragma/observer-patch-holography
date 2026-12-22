"""Cancellation at 6 after moving an opponent outside its three edges."""


def verify():
    from . import (
        compare,
        early,
        forecast,
        mixed,
        mixed_draw,
        precision,
        sample,
        settle,
        settle_cross,
    )

    if not __debug__:
        raise RuntimeError("Enable assertions")
    clocks = settle.verify()
    model = forecast.verify()
    for row in clocks:
        arm = model["panels"][str(row["source"])]
        sign = str(row["sign"])
        exact = row["phase_given_strict"][4]
        unseen = row["exclude_face4"]["strict_tag4_if_excluding_since_opening"]
        for name, expected in (("all", exact), ("without_face4", unseen)):
            one = arm[name]["signs"][sign]
            settle.check(one["bins"]["all"]["tag4"], expected)
            if name == "without_face4":
                settle.check(
                    one["bins"]["all"]["strict"],
                    one["keep_prelaunch"] * row["exclude_face4"]["strict_per_launch"],
                )
    draws = sample.verify()
    measured = compare.verify(draws, model)
    resolution = precision.verify(draws)
    for source in ("10", "12"):
        for name in ("all", "without_face4"):
            obs = measured[source][name]
            lo, hi = obs["slope"]["bounds"]
            assert lo < model["panels"][source][name]["signs"]["1"]["step"] < hi
    assert measured["10"]["wait"]["upper_tail"] < 1e-10
    assert measured["12"]["wait"]["upper_tail"] > 0.1
    first = measured["10"]["direction"]
    assert abs(first["observed"] - first["prediction"]) < 3 * first["se"]
    assert first["erased_upper_tail"] < 1e-12
    support = settle_cross.verify()
    result = mixed.verify()
    short = early.verify()
    assert short["overlap_sq"] == result["recovered"]["overlap_sq"]
    observed = mixed_draw.verify()
    expected = result["direct"]["9"]["interaction"][1]
    assert abs(observed["contrast"] - expected) < 3 * observed["standard_error"]
    return dict(
        single=measured,
        theory=model,
        clocks=clocks,
        support=support,
        double=result,
        early=short,
        resolution=resolution,
        sample=observed,
    )
