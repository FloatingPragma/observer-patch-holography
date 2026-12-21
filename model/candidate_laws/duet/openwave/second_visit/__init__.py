"""Two successive free visits of the same signed load."""


def verify():
    from . import audit, confirm, echo, filters, sample, visit

    motion = visit.verify()
    rates = filters.verify()
    other = echo.verify()
    draws = sample.verify()
    repeat = confirm.verify()
    counts = audit.audit(draws, repeat, other)
    for s, data in motion["signs"].items():
        i = int(s == "-1")
        for label, n in (("first_mark", 1), ("all_marks", 0)):
            panel = other["panels"][i][label]
            for k, name in enumerate(("4", "0")):
                line = panel["refund_tags"][name]
                for m, key in ((0, "shared_total"), (1, "shared_on_first_0_mark")):
                    joint = data["outcomes"][f"{n}/{m}"][k + 1][0]
                    assert abs(joint / data["tags"][str(n)][k] - line[key]) < 1e-9
        assert all(repeat["covered"][s])
        assert rates[s]["0"]["p0"] < rates[s]["6"]["p0"]
        assert (
            abs(rates[s]["0"]["angle"] - motion["calibration"]["readings"]["angle"])
            < 1e-7
        )
    assert max(repeat["rate_p"], repeat["tag_p"]) < 0.005
    return dict(rates=rates, confirm=repeat, counts=counts, motion=motion)
