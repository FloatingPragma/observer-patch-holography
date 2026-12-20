"""Check the recovery certificates independently of source identification."""

import numpy as np
from . import information as info, frames
from .test_exchange import check


def test_recovery():
    r = check(info)
    assert (
        r["correlation"]["raw"]["r"] > 0.55
        and r["correlation"]["residual"]["tail"] > 0.05
    )
    assert r["last"]["minimal"] == [[2]]
    stream = r["stream"]
    assert stream["minimal"] == [[0, 2, 5, 7]]
    assert stream["two"]["obstruction"]["error_gap"] > 0.05
    assert [s["pair_obstructions"] for s in stream["counts"]] == [1, 8, 28, 52, 53]
    assert stream["first_minimal"]["audit"]["noise_margin"] > 0
    # Direct check on all 48 original means, including opposite signs,
    # with an independently known calibration from the central recurrence.
    _, (i, _, _) = next(info.runs.load())
    c = info.balance.loops(i, info.balance.design(i)[0]).astype(int)
    model = info.bearing.forecasts(c)
    measured, _ = info.contrast()
    np.testing.assert_allclose(model[1::2], measured, atol=1e-10)
    for name, last in (("last", True), ("stream", False)):
        extra = r[name]["minimal"][0]
        cols = info.bearing.CHANNELS["local"] + [k for z in extra for k in (z, z + 12)]
        assert set(cols).isdisjoint(info.TARGET)
        transform = np.linalg.lstsq(
            info.source(measured, cols), info.goal(measured, last), rcond=1e-8
        )[0]
        np.testing.assert_allclose(
            info.source(model, cols) @ transform, info.goal(model, last), atol=1e-10
        )
        assert np.linalg.norm(transform, 2) < 1
        for z in extra:
            mask = [k for k in cols if k not in (z, z + 12)]
            a, b = info.source(model, mask), info.goal(model, last)
            assert np.linalg.eigvalsh(a @ a.T - b @ b.T).min() < -1e-6


def test_diamond_design():
    r = check(frames)
    assert r["measured_diamonds"] == 0
    assert r["withheld"] == [2, 7, 6]
    np.testing.assert_allclose(r["dyad_eigenvalues"], [0.8] * 5 + [2])
    for x in r["design_checks"]:
        assert (x["moving_rank"], x["selected_rank"]) == (9, 10)
        assert x["prediction_error"] < 1e-10
