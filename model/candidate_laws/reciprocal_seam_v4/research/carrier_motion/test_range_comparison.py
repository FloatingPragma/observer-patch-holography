"""Independent checks of the range predictor and the common-scale test."""

import csv
import json

import numpy as np
import pytest
from flint import ctx

from . import common_scale as c
from . import range_comparison as r


def test_three_and_two_axes():
    rng = np.random.default_rng(415)
    x = rng.normal(size=(9, 3))
    y = rng.normal(size=(36, 3))
    for d in [2, 3]:
        D = np.square(x[:, None, :d] - y[None, :, :d]).sum(axis=-1)
        train, test = D[:, ::2], D[:, 1::2]
        stats = r.compare(train, test)["errors"]
        assert stats[d - 2]["normalized_rmse"] < 1e-12
        if d == 3:
            assert stats[0]["normalized_rmse"] > 0.001
        mean, U, _ = r.basis(train)
        target, first = r.hide(mean, U, test, d, [1])
        test[1] += 50
        changed, second = r.hide(mean, U, test, d, [1])
        np.testing.assert_array_equal(first, second)
        np.testing.assert_allclose(changed - target, 50)


def test_scale_and_units():
    w = json.loads((r.HERE / "range_comparison.json").read_text())
    assert w["data_sha256"] == r.SHA
    assert w["echo_sha256"] == r.digest(r.ECHO)
    assert w["raw_frames"] == 480
    series = [y for x in w["real"].values() for y in x.values()]
    assert sum(s["errors"][0]["count"] for s in series) == 13440
    assert all(s["incomplete_columns"] == 0 for s in series)
    assert (
        sum(
            s["errors"][0]["normalized_mse"] > s["errors"][1]["normalized_mse"]
            for s in series
        )
        == 4
    )
    ctr = w["radio_calibration"]
    for key, z in ctr.items():
        assert z["reference_only_check"]["errors"][1]["normalized_rmse"] < 1e-12
        assert all((q["rms_to_plane"] < 1) == (key == "climb") for q in z["by_channel"])
    assert 7.42 < ctr["climb"]["four_channel_mean"]["reference_rms_budget"] < 7.421
    assert all(v["rms_to_plane"] < 5e-10 for v in w["material_calibration"].values())
    assert abs(r.projection(4**2 + 8, 1**2 + 8, 3) - 4) < 1e-14


def test_best_plane_is_not_an_axis_test():
    # Rotating the whole reference must not change the planar lower bound.
    x = np.array([[1, 1, 1], [-1, -1, 1], [-1, 1, -1], [1, -1, -1]], float)
    R = np.linalg.qr(np.random.default_rng(866).normal(size=(3, 3)))[0]
    q = r.residuals(x @ R + 5, x @ R + 5)
    assert abs(q["best_plane_rms"] - 1) < 1e-13
    assert r.residuals(x * 3, x)["rms_to_plane"] > 1


def test_common_dispersion_and_sign():
    q = c.report()
    saved = json.loads((r.HERE / "common_scale.json").read_text())
    assert q == saved
    assert q["guides"] and len(q["guides"]) == 9 and q["comparisons"] == 36
    assert q["speed_ratio"][0] > 1.000112 and q["speed_ratio"][1] < 1.000185
    assert q["controls_outside_uniform"] == 72
    # Reverse the independently registered phase check. Keeping only
    # R2 and R4 would leave the sign of the square root ambiguous.
    with c.INPUT.open() as f:
        row = next(z for z in csv.DictReader(f) if z["pattern"] == "uniform")
    sign = next(
        t
        for t in json.loads(c.SIGN.read_bytes())["tests"]
        if t["holder"] == int(row["return_holder"]) and t["key"] == row["profile"]
    )
    with ctx.workprec(160), pytest.raises(ValueError, match="phase"):
        c.evaluate(row, {**sign, "phase_check": sign["direct"]["opposite"]})
