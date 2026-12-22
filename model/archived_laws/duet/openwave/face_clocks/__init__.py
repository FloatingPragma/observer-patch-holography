"""Five observers between two meetings, before the departure of a free sign."""


def verify():
    import numpy as np

    from . import compare, forecast, phase, repeat, sample, settle

    if not __debug__:
        raise RuntimeError("Enable assertions")
    domain = settle.verify()
    theory = forecast.verify()["panels"]
    rows = sample.verify()
    measured = compare.verify(rows)
    audit = repeat.verify(rows)
    detector = phase.verify()
    for sign in ("1", "-1"):
        for arm in forecast.PLACES:
            for cohort in ("all", "ready", "wait"):
                target = theory[sign][arm][cohort]
                predicted = detector["panels"][sign][arm][cohort]
                for key in (
                    "outcomes",
                    "questions",
                    "ticks",
                    "end_ready",
                    "shared",
                    "shared_ticks",
                ):
                    np.testing.assert_allclose(
                        predicted[key], target[key], atol=1e-7, rtol=0
                    )
    assert measured["max_theory_residual"] < 3
    assert measured["max_filtered_residual"] < 3
    # Keep the two missed intervals visible, even on a successful replay.
    assert all(a["interval95"][1] < 1 for a in audit["first"]["cycles"].values())
    lo, hi = audit["second"]["interval95"]
    assert 0.975 < lo < 1 < hi
    return dict(
        domain=domain, forecast=theory, counts=measured, repeat=audit, phase=detector
    )
